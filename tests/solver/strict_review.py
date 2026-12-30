"""Verify archived and new strict runs, then compare every field at every step.

The replay results are kept apart from direct migration. Native comparison
reports are checked by a second reader. The one-step checks remain the
existing gate. The longer series and compatibility tests are supplemental.
"""
from argparse import ArgumentParser
from collections import Counter
from contextlib import ExitStack
from itertools import combinations
import json
import math
from pathlib import Path
import re
from tempfile import TemporaryDirectory

import numpy as np

from acceptance import TOLERANCE
from audit_e945c4c.lectura import SOL, comparar, exigir, huella, salida, tabla, vtk
from check_profiles import check
from check_reference_fields import p0_stiffness
from guide_compatibility import interval, separation
from p0_dispatch_check import package, vertex_rows
from p0_kernel_pairs import opened, threshold
from p0_precision import geometry
from profile_matrix import record
from replay_109 import pins as gate_pins
from strict_project import CASES, LIMITS, OLD, PROFILES, check_project, compare, inputs, inspect_log, normalize

COMMIT = '10f88fb30e8eb0eca347c280d9906b367ebf695e'
SERIES = 52640910971
STOCK = 52640910826
SYSTEMS = ('linux','windows')
FOLDERS = dict(reference='baseline-strict/', replay='matched-strict/', current='')
PREVIOUS = {
    'archive': gate_pins()['archive'],
    'linux': dict(name='18181931560-solver-linux.zip',
                  sha256='d1bc869e4a60f6bfd6e9a7e5bbf1512317985a6fb5178d98e2cfe7e3615b99f8'),
    'windows': dict(name='18181592349-solver-windows.zip',
                    sha256='95c6b54d17c8d5c7c86700a901148dedc6cbc41c76dfcd1f93bc597f049ef774'),
    'package': dict(name='18180294544-besle-2.1.1-windows-x64.zip',
                    sha256='f8451dd00a66c80e40b395919409a266143ae66468d18d07e1470e95322f1211'),
}
WIN_BUILD = '4d44395f5d8ec718a3ced575b0414f7ea527c3e6'
WIN_ENGINE = 'cec98ea244beae76f01e482b180179c4c2e15b39db1da58274e0db5d5db9b1f1'
FIELDS = ('POINTS', *SOL)
NAMES = [f'Results_{i}.vtk' for i in range(1,201)]


def check_metrics(report, row, steps):
    exigir(not report.get('structural_errors') and report['files'] == steps and
           report['tokens'] == steps*29775 and report['violations'] == row['violations'] and
           report['status'] == row['status'] and
           math.isclose(report['relative_l2_error'], row['relative_l2'], rel_tol=2.e-11, abs_tol=0.),
           'Independent comparator disagreement')


def measure(left, right, xyz, ids, details, key, step):
    m = comparar(left,right)
    exigir(m['total'] == 29775, 'Unexpected P0 token count')
    sites = vertex_rows(left, right, ids, xyz) if m['excesos'] else []
    exigir(sum(len(x['rows']) for x in sites) == m['excesos'], 'Missing locations')
    disjoint = 0
    for site in sites:
        name = site['field']
        i, j = site['rows'][0]-1, site['component']-1
        a, b = left[name][i,j], right[name][i,j]
        gap = float(separation(interval(np.array([a])),interval(np.array([b])))[0])
        if gap > 0:
            disjoint += len(site['rows'])
        terms = stress_terms(left, right, i, j) if name=='Sigma_ij' else dict(
            strain_term_mpa=None, residual_change_mpa=None, exceeds_alone=None)
        details.append(dict(pair=key, step=step, **{k:v for k,v in site.items()
                            if k not in ('rows','gap','disjoint')}, rows=' '.join(map(str,site['rows'])),
                            multiplicity=len(site['rows']), gap_lower_bound=gap,
                            ratio_to_limit=float(abs(b-a)/threshold(a)), **terms))
    return dict(pair=key, step=step, violations=m['excesos'], disjoint=disjoint,
                sites=len(sites), relative_l2=m['L2'], status='passed' if m['pasa'] else 'failed',
                reference_sq=m['suma_ref2'], difference_sq=m['suma_error2'],
                **{k:sum(m['campos'][k]['excesos']) for k in FIELDS})


def stress_terms(left, right, i, j):
    """Split the signed change at one site using P0's diagonal constitutive relation."""
    a,b = (f['Sigma_ij'][i,j] for f in (left,right))
    x,y = (f['Epsilon_ij'][i,j] for f in (left,right))
    physical = 200000.*(y-x)
    residual = (b-200000.*y)-(a-200000.*x)
    limit = threshold(a)
    which = [name for name,v in [('strain',physical),('residual',residual)] if abs(v)>limit]
    return dict(strain_term_mpa=float(physical), residual_change_mpa=float(residual),
                exceeds_alone='+'.join(which) or 'neither')


def read_vtk(raw, name, xyz):
    f = vtk(raw, 1440, name)
    exigir(abs(f['POINTS']-f['Disp']-xyz).max() < 1.e-15, 'Unexpected P0 coordinates')
    return f


def single(z, system, label, out, tables):
    """Verify each one-step measurement against its saved and recomputed decisions."""
    xyz, ids, _ = geometry()
    observed = {}
    for prefix, count in [('baseline-strict',20),('strict',22)]:
        folder = out/prefix
        folder.mkdir(parents=True, exist_ok=True)
        (folder/'compile_commands.json').write_bytes(z.read(prefix+'/compile_commands.json'))
        check(folder, prefix, count)
    for case in CASES:
        paths, kernels, raw = {}, set(), {}
        for mode,prefix in FOLDERS.items():
            sub = prefix+case+'/'
            folder = out/sub
            files = [*inputs(case,mode=='reference'), 'BESLE.log', 'Results/'+NAMES[0]]
            if mode != 'reference':
                files.append('Results/run_parameters.txt')
            exigir([n for n in z.namelist() if n.startswith(sub) and n.endswith('.vtk')] ==
                   [sub+'Results/'+NAMES[0]], 'Unexpected one-step inventory')
            for name in files:
                (folder/name).parent.mkdir(parents=True,exist_ok=True)
                (folder/name).write_bytes(z.read(sub+name))
            info = check_project(folder,case,mode,1)
            kernels.add(info['kernel'])
            paths[mode] = folder/'Results'
            raw[mode] = (paths[mode]/NAMES[0]).read_bytes()
            observed[system,case,mode] = raw[mode]
        exigir(len(kernels) == 1, 'Changed one-step kernel')
        for mode in ('current','replay'):
            key = '/'.join((label,system,case,mode))
            data = [read_vtk(raw[k],NAMES[0],xyz) for k in ('reference',mode)]
            result = measure(*data,xyz,ids,tables['single_sites'],key,1)
            report = compare(paths['reference'],paths[mode],1)
            check_metrics(report,result,1)
            if mode == 'current':
                saved = record(z,'baseline-strict/'+case+'/migration.json')
                exigir(all(saved['tolerance'][k] == v for k,v in LIMITS.items()) and
                       all(saved[k] == v for k,v in report.items()), 'Original migration mismatch')
            tables['single'].append(dict(batch=label,system=system,case=case,mode=mode,
                kernel=next(iter(kernels)),identical=raw['reference']==raw[mode],
                reference=huella(raw['reference']),target=huella(raw[mode]),**result))
    return observed


def verify_runtime(z, prefix, mode, case, expected):
    data = record(z,prefix+'runtime.json')
    env = data['settings']
    is_replay = mode == 'replay'
    exigir(data['binary']['sha256'] == expected and data['exit'] == 0 and len(data['rank_modules']) == 2
           and all(env[k] == '1' for k in ('GOTO_NUM_THREADS','OMP_NUM_THREADS','OPENBLAS_NUM_THREADS',
                                          'MKL_NUM_THREADS'))
           and env.get('BESLE_DRM_MASS') == ('inverse' if is_replay else None)
           and env.get('BESLE_STRESS_RECOVERY') == ('legacy' if is_replay else None)
           and env.get('OPENBLAS_CORETYPE') == (None if case == 'auto-blas' else 'Sandybridge'),
           'Runtime identity or settings')
    libraries = set()
    for paths in data['rank_modules'].values():
        modules = [data['modules'][p] for p in paths]
        blas = [m['sha256'] for m in modules if 'openblas' in m['name'].lower()]
        exigir(len(blas) == 1 and any('mpi' in m['name'].lower() for m in modules), 'Runtime libraries')
        libraries.add(blas[0])
    exigir(len(libraries) == 1, 'Different BLAS within one run')
    return libraries.pop(),data['seconds']


def series(z, system, tables, temp):
    host, checks = record(z,'host.json'),record(z,'checks.json')
    exigir(host['commit'] == COMMIT and int(host['run']) == SERIES and host['source'] == OLD
           and host['steps'] == 200 and host['system'].lower().startswith(system)
           and set(checks) == set(CASES), 'Unexpected runner or cases')
    if system == 'windows':
        exigir(host['installed_build'] == WIN_BUILD and host['binary']['sha256'] == WIN_ENGINE, 'Installer')
    for side,count in [('before',20)]+([('after',22)] if system == 'linux' else []):
        (temp/'compile_commands.json').write_bytes(z.read(side+'.json'))
        check(temp,'strict',count)
    sources, reports = {}, {}
    for case in CASES:
        report = record(z,case+'/migration/migration.json')
        exigir(report['case'] == case and report['steps'] == 200 and report['expected_source'] == OLD and
               report['solver'] == host['binary']['sha256'] and report['mpi'] == host['mpi']['sha256'] and
               set(report['runs']) == set(PROFILES) and report['tolerance'] == TOLERANCE and
               report['checks'] == checks[case] and report['migration_status'] == checks[case]['current']['status'],
               'Different migration records')
        kernels, libraries = set(), set()
        for mode in PROFILES:
            prefix = case+'/'+('reference/' if mode=='reference' else 'migration/'+mode+'/')
            binary = host['previous'] if mode=='reference' else report['solver']
            lib,seconds = verify_runtime(z,prefix,mode,case,binary)
            libraries.add(lib)
            data = report['runs'][mode]
            exigir(data['profile'] == mode and data['steps'] == 200 and set(data['vtk']) == set(NAMES),
                   'Different run inventory')
            log = z.read(prefix+'BESLE.log')
            kernel = inspect_log(log.decode('utf8',errors='replace'),case,mode,200)
            exigir(kernel == data['kernel'] and data['log'] == huella(log), 'Run log mismatch')
            kernels.add(kernel)
            for name, content in inputs(case,mode=='reference').items():
                raw = z.read(prefix+name)
                exigir(huella(raw)==data['files'][name] and normalize(raw)==normalize(content), 'P0 inputs')
            root = prefix+'Results/'
            exigir({n[len(root):] for n in z.namelist() if n.startswith(root) and n.endswith('.vtk')}
                   == set(NAMES), 'Missing or extra native outputs')
            if mode!='reference':
                params = normalize(z.read(root+'run_parameters.txt')).decode()
                load = re.search(r'\bBOX_FACE_2\s*=\s*([^,]+)',params)
                exigir(load and float(load[1].replace('D','E')) == (1.e8 if case=='legacy' else 5.e7)
                       and re.search(r'\bTIME_STEPS\s*=\s*200\b',params)
                       and 'Steps scheduled: 200\n' in params and 'Active MPI processes: 2\n' in params,
                       'Effective parameters')
                reports[system,case,mode] = checks[case][mode]
            sources[system,case,mode] = (z,root,data['vtk'])
            tables['runs'].append(dict(system=system, case=case, mode=mode, kernel=kernel,
                seconds=seconds, cpu=host['cpu'], binary=binary, openblas=lib, log=huella(log)))
        exigir(len(kernels)==len(libraries)==1,'Unpaired dispatch or OpenBLAS library')
        exigir(report['runs']['current']['files']==report['runs']['replay']['files'], 'Changed inputs')
    return sources, reports


def plan():
    """Separate archive replay, direct migration, portability, and dispatch."""
    pairs = []
    for os in SYSTEMS:
        for case in CASES:
            for mode in ('replay','current'):
                pairs.append(('replay' if mode == 'replay' else 'direct',
                              (os,case,'reference'),(os,case,mode)))
        for mode in PROFILES:
            pairs.append(('dispatch',(os,'half',mode),(os,'auto-blas',mode)))
        for case in ('half','auto-blas'):
            pairs.append(('installed',('package','half','current'),(os,case,'current')))
            for mode in PROFILES:
                pairs.append(('earlier-installer',('package','half','archive'),(os,case,mode)))
    pairs.append(('package-control',('package','half','archive'),('package','half','current')))
    for case in CASES:
        for mode in PROFILES:
            pairs.append(('platform',('linux',case,mode),('windows',case,mode)))
    for a,b in [('half','auto-blas'),('auto-blas','half')]:
        pairs.append(('crossed-references',('linux',a,'reference'),('windows',b,'reference')))
    return pairs


def reference_pairs(rows):
    """Every pair of the four strict 50 MPa references and the earlier installer."""
    group = {'package/half/archive'}|{s+'/'+c+'/reference' for s in SYSTEMS for c in ('half','auto-blas')}
    selected = [r for r in rows if r['left'] in group and r['right'] in group]
    want = {frozenset(p) for p in combinations(group,2)}
    actual = {frozenset((r['left'],r['right'])) for r in selected}
    exigir(len(selected)==len(want) and actual==want, 'Incomplete historical comparisons')
    return selected


def summarize(rows):
    exigir(len(rows) == 200 and {r['step'] for r in rows} == set(range(1,201)), 'Step inventory')
    num = math.fsum(r['difference_sq'] for r in rows)
    den = math.fsum(r['reference_sq'] for r in rows)
    exigir(math.isfinite(num) and math.isfinite(den) and num>=0 and den>0, 'Invalid norms')
    l2 = math.sqrt(num/den)
    counts = {k:sum(r[k] for r in rows) for k in ('violations','sites','disjoint','identical',*FIELDS)}
    exigir(sum(counts[k] for k in FIELDS) == counts['violations'], 'Unexplained change')
    return dict(status='passed' if counts['violations']==0 and l2<=LIMITS['max_relative_l2'] else 'failed',
                relative_l2=l2, first_violations=next(r['violations'] for r in rows if r['step']==1),
                passed_steps=sum(r['status']=='passed' for r in rows), **counts)


def compare_series(sources, reports, singles, tables):
    xyz, ids, _ = geometry()
    stiffness = p0_stiffness()
    exigir(np.array_equal(stiffness,np.eye(6)*200000.),'Unexpected P0 stiffness')
    pairs = plan()
    buckets = {pair:[] for pair in pairs}
    material = {k:dict(violations=0,max_mpa=0.,entries=0) for k in sources}
    for i, name in enumerate(NAMES, 1):
        if i == 1 or i%50 == 0:
            print('Reading native step',i,flush=True)
        cache, fields, hashes = {}, {}, {}
        for key, (z, root, pins) in sources.items():
            raw = z.read(root+name)
            h = huella(raw)
            exigir(pins is None or pins[name] == h,'VTK checksum')
            if h not in cache:
                cache[h] = read_vtk(raw,name,xyz)
            f = fields[key] = cache[h]
            hashes[key] = h
            residual = abs(f['Sigma_ij']-f['Epsilon_ij']@stiffness.T)
            item = material[key]
            item['entries'] += residual.size
            item['violations'] += int((residual>threshold(f['Sigma_ij'])).sum())
            item['max_mpa'] = max(item['max_mpa'],float(residual.max()))
            if i == 1 and key[0]!='package':
                for label, shorter in singles.items():
                    base = shorter[key]
                    tag = label+'-first/'+('/'.join(key))
                    r = measure(read_vtk(base,name,xyz),f,xyz,ids,tables['first_sites'],tag,i)
                    tables['first'].append(dict(batch=label,system=key[0],case=key[1],profile=key[2],
                        identical=huella(base)==h,short_sha256=huella(base),full_sha256=h,**r))
        for kind, a, b in pairs:
            tag = '/'.join(a)+' vs '+'/'.join(b)
            row = measure(fields[a],fields[b],xyz,ids,tables['locations'],tag,i)
            row['identical'] = hashes[a]==hashes[b]
            tables['steps'].append(row)
            buckets[kind,a,b].append(row)
    for (kind,a,b), group in buckets.items():
        row = summarize(group)
        if kind in ('direct','replay'):
            expected = reports[b]
            check_metrics(expected,row,200)
            exigir(row['identical'] == expected['identical'], 'Byte comparison')
        tables['pairs'].append(dict(kind=kind,left='/'.join(a),right='/'.join(b),**row))
    for key,item in material.items():
        exigir(item['entries']==1728000,'Incomplete constitutive check')
        tables['material'].append(dict(source='/'.join(key),**item))


def validate_manifest(spec):
    exigir(set(spec) == {'solver-'+s for s in SYSTEMS}|{'series-'+s for s in SYSTEMS}, 'ZIP inventory')
    for kind in ('solver','series'):
        for system in SYSTEMS:
            item = spec[kind+'-'+system]
            suffix = 'solver-'+system if kind=='solver' else 'strict-series-'+system.capitalize()
            exigir(item['commit']==COMMIT and item['run']==(SERIES if kind=='series' else STOCK) and
                   re.fullmatch(r'\d+-'+suffix+r'\.zip',item['name']) and
                   re.fullmatch('[a-f0-9]{64}',item['sha256']), 'Unrecognized input')


def run(data, manifest, out):
    spec = json.loads(manifest.read_bytes())
    validate_manifest(spec)
    exigir(TOLERANCE == LIMITS,'Tolerance drift')
    out.mkdir(parents=True,exist_ok=False)
    tables = {k:[] for k in ('single','single_sites','runs','material','first','first_sites',
                              'pairs','steps','locations')}
    with ExitStack() as stack, TemporaryDirectory() as tmp:
        sources, reports = {}, {}
        for key,mode,commit in [('archive','archive',PREVIOUS['archive']['commit']),('package','current',WIN_BUILD)]:
            meta,seq,nml = package(opened(stack,data,PREVIOUS[key]),key=='archive')
            exigir(normalize(nml)==normalize(inputs('half',False)['BESLE.nml'])
                   and meta['commit']==commit, 'Package identity or inputs')
            if mode=='current':
                exigir(meta['modules']['besle.exe']==WIN_ENGINE, 'Different installed executable')
            sources['package','half',mode] = seq
        singles = {'4d44395':{},'10f88fb':{}}
        for system in SYSTEMS:
            for name, pin in (('4d44395',PREVIOUS[system]),('10f88fb',spec['solver-'+system])):
                short = opened(stack,data,pin)
                singles[name].update(single(short,system,name,Path(tmp)/system/name,tables))
            archive = opened(stack,data,spec['series-'+system])
            data0, report0 = series(archive,system,tables,Path(tmp))
            sources.update(data0)
            reports.update(report0)
        compare_series(sources,reports,singles,tables)
        tables['references_50mpa'] = reference_pairs(tables['pairs'])
    for key, rows in tables.items():
        if rows:
            tabla(out/(key+'.csv'),rows)
    totals = {kind:dict(Counter(r['status'] for r in tables['pairs'] if r['kind']==kind))
              for kind in sorted({r['kind'] for r in tables['pairs']})}
    gate = {name:dict(Counter(r['status'] for r in tables['single']
            if r['batch']==name and r['mode']=='current')) for name in singles}
    salida(out/'summary.json',dict(trial=COMMIT, historical=OLD, sources=spec, prior=PREVIOUS,
           installed=WIN_BUILD, tolerance=LIMITS, comparison_totals=totals,
           original_first_step=gate, counts={k:len(v) for k,v in tables.items()}, diagnostic_only=True))
    print('Original gate:',gate,'Independent 200-step experiments:',totals,flush=True)


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    for arg in ('data','manifest','out'):
        parser.add_argument(arg,type=Path)
    run(**vars(parser.parse_args()))
