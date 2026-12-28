"""Recheck twelve archived migrations. Cross two solvers with four scaling options.

No candidate, baseline, tolerances or release decisions are changed. The ZIP
digests identify specific experiments, not interchangeable validation inputs.
"""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile
import json
import os
import platform
import re
import subprocess
import sys

import numpy as np

from acceptance import TOLERANCE, compare
from audit_e945c4c.lectura import comparar, exigir, fichero, huella, normalizar, salida, tabla, vtk
from check_reference_fields import p0_stiffness
from migration_exact import CASES, error, read_block, series, TRIAL as ALT_TRIAL
from p0_dispatch_check import vertex_rows
from p0_inverse_check import (BASE, FILES, HASHES, MODES, TRACE, TRIAL, VTK, check_build, geometry,
                              inputs, record, replay, tolerance, unpack)
from p0_module_check import material_change
from p0_precision import ROOT, project
from replay_109 import migrations, pins, PLATFORMS

HERE = Path(__file__).resolve().parent
PROFILES = {'baseline-strict':'matched-strict', 'baseline':'fast-match'}
VARIANTS = (*PROFILES, *PROFILES.values(), 'standard')
METHODS = ('inverse', 'direct', 'scaled-inverse', 'scaled-direct',
           'rows-inverse', 'rows-direct', 'columns-inverse', 'columns-direct')
CASES_FULL = (*CASES, 'auto-full')


def sources():
    old = pins()
    extra = json.loads((HERE/'migration-inputs.json').read_text())
    exigir(set(extra) == {g+'-'+s for g in ('local','migration') for s in PLATFORMS}
           and all(v['commit']==(TRIAL if k.startswith('local-') else ALT_TRIAL)
                   for k,v in extra.items()), 'Trace manifest')
    return {**{k:v for k,v in old.items() if k.startswith('solver-')}, **extra}


def checked_zip(folder, key):
    item = sources()[key]
    p = folder/item['name']
    exigir(fichero(p) == item['sha256'], 'Archive identity '+key)
    z = ZipFile(p)
    if len(z.namelist()) != len(set(z.namelist())):
        z.close()
        raise ValueError('Repeated entries in '+key)
    return z


def archived(z, system, path):
    """Select named records only. Check logs and the actual inputs of each run."""
    old = (HERE/'config/legacy.nml').read_bytes()
    new = (ROOT/'BESLE.nml').read_bytes()
    xyz, _, _ = geometry()
    result, metadata = {}, []
    for case in CASES:
        cores = set()
        for profile in VARIANTS:
            standard = profile == 'standard'
            prefix = ('' if standard else profile+'/') + case + '/'
            nml = old if profile in PROFILES or case == 'legacy' else new
            if case != 'legacy':
                exigir(nml.count(b'1.0000000000000000d8') == 1, 'Load count')
                nml = nml.replace(b'1.0000000000000000d8', b'5.0000000000000000d7')
            actual = normalizar(z.read(prefix+'BESLE.nml'))
            exigir(normalizar(nml) == actual, prefix+' configuration')
            for f in FILES:
                exigir(normalizar(z.read(prefix+f)) == normalizar((ROOT/f).read_bytes()), prefix+f)
            log = z.read(prefix+'BESLE.log').decode(errors='replace')
            exigir('TOTAL PROCESSING TIME' in log and 'MUMPS ERROR' not in log and
                   re.findall(r'Active MPI processes:\s*(\d+)', log) == ['2'] and
                   re.findall(r'STEP :\s*(\d+)', log) == ['1'] and
                   log.count('DRM mass ordered solve') == (10 if standard else 0) and
                   ('Stress recovery: balanced DGESV' in log) == standard and
                   ('Stress recovery: legacy inverse' in log) == (profile in PROFILES.values()),
                   'Log '+prefix)
            kernels = re.findall(r'\bCore:\s*([\w-]+)', log)
            if standard and case == 'legacy':
                # run-config.sh redirects only stdout for this command.
                exigir(not kernels, 'Unexpected legacy log format')
            else:
                exigir(len(kernels) == 2 and kernels[0] == kernels[1], 'OpenBLAS '+prefix)
                cores.add(kernels[0])
            name = prefix+'Results/'+VTK
            exigir([n for n in z.namelist() if n.startswith(prefix) and n.endswith('.vtk')] == [name],
                   prefix+' file set')
            raw = z.read(name)
            fields = vtk(raw, 1440, VTK)
            exigir(np.max(abs(fields['POINTS']-fields['Disp']-xyz)) < 1.e-15, prefix+' geometry')
            result[profile,case] = fields, huella(raw)
            dest = path/system/prefix
            (dest/'Results').mkdir(parents=True, exist_ok=False)
            (dest/'Results'/VTK).write_bytes(raw)
            if profile in PROFILES:
                saved = record(z, prefix+'migration.json')
                exigir(all(saved['tolerance'][k] == v for k,v in TOLERANCE.items()), 'Threshold drift')
                salida(dest/'migration.json', saved)
            metadata.append(dict(system=system, profile=profile, case=case, nml_sha256=huella(actual),
                                 vtk_sha256=huella(raw), observed_kernel=kernels[0] if kernels else '',
                                 kernel_records=len(kernels)))
        exigir(len(cores) == 1 and (case == 'auto-blas' or cores == {'Sandybridge'}), case+' dispatch')
    return result, metadata


def check_pair(a, b, official):
    c = comparar(a,b)
    exigir((official['status'] == 'passed') == c['pasa'] and
           official['tokens'] == c['total'] and official['violations'] == c['excesos'] and
           not official['structural_errors'] and official['files'] == 1 and
           np.isclose(official['relative_l2_error'], c['L2'], rtol=1e-12, atol=0), 'Independent comparison')
    return c


def dispatch_terms(old_auto, old_fixed, new_fixed, new_auto):
    """Signed path at the same 50 MPa input. Terms do not assume additivity of errors."""
    a,b,c,d = map(lambda x: Fraction(float(x)), (old_auto,old_fixed,new_fixed,new_auto))
    exigir((b-a)+(c-b)+(d-c) == d-a, 'Dispatch path')
    return dict(old_auto_to_fixed_MPa=float(b-a), fixed_migration_MPa=float(c-b),
                new_fixed_to_auto_MPa=float(d-c), total_MPa=float(d-a))


def archive_checks(data, out):
    xyz, ids, _ = geometry()
    e = p0_stiffness()[0,0]
    fields, meta, rows, sites, switches, paths = {}, [], [], [], [], []
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        for system in PLATFORMS:
            with checked_zip(data, 'solver-'+system) as z:
                fields[system], logs = archived(z, system, root)
                meta.extend(logs)
        checks = migrations(root)
        exigir(len(checks) == 12, 'Incomplete migration inventory')
        for system in PLATFORMS:
            val = fields[system]
            for p in VARIANTS:
                prefix = root/system/('' if p == 'standard' else p)
                auto = val[p,'auto-blas'][0]
                fixed = val[p,'half'][0]
                change = compare(prefix/'half/Results', prefix/'auto-blas/Results', 1)
                c = check_pair(fixed, auto, change)
                switches.append(dict(system=system, profile=p, status=change['status'],
                    violations=c['excesos'], relative_l2=c['L2'], max_disp_m=c['campos']['Disp']['max_abs'],
                    max_stress_MPa=c['campos']['Sigma_ij']['max_abs']))
            for profile, control in PROFILES.items():
                for case in CASES:
                    k = '/'.join((system,profile,case))
                    a, start = val[profile,case]
                    b, end = val['standard',case]
                    match, same = val[control,case]
                    direct = checks[k]
                    c = check_pair(a,b,direct)
                    matched = compare(root/system/profile/case/'Results', root/system/control/case/'Results',1)
                    check_pair(a,match,matched)
                    label = dict(system=system, profile=profile, case=case, strict=profile=='baseline-strict')
                    rows.append(dict(**label, status=direct['status'], violations=c['excesos'],
                        relative_l2=direct['relative_l2_error'], tokens=direct['tokens'],
                        max_disp_m=c['campos']['Disp']['max_abs'], matched=matched['status'],
                        matched_identical=start==same, matched_violations=matched['violations'],
                        matched_l2=matched['relative_l2_error']))
                    locations = vertex_rows(a,b,ids,xyz)
                    exigir(sum(len(v['rows']) for v in locations) == c['excesos'], 'Unlocated '+k)
                    for loc in locations:
                        exigir(loc['field'] == 'Sigma_ij', 'Unexpected field '+k)
                        i,j = loc['rows'][0]-1,loc['component']-1
                        x,y = loc['reference'],loc['candidate']
                        for f in (a,b):
                            vals = f['Epsilon_ij'][np.array(loc['rows'])-1,j]
                            exigir((vals == vals[0]).all(), 'Repeated strain '+k)
                        terms = material_change(x,y,a['Epsilon_ij'][i,j],b['Epsilon_ij'][i,j],e,tolerance(x))
                        sites.append(dict(**label, **loc, limit_MPa=tolerance(x), delta_MPa=y-x,
                                          ratio=abs(y-x)/tolerance(x), **terms))
                        if case == 'auto-blas':
                            path = dispatch_terms(x,val[profile,'half'][0]['Sigma_ij'][i,j],
                                                  val['standard','half'][0]['Sigma_ij'][i,j],y)
                            paths.append(dict(**label, tensor=loc['tensor'], rows=loc['rows'], **path))
    for name, table in (('inventory',meta),('migrations',rows),('locations',sites),
                        ('dispatch',switches),('dispatch_terms',paths)):
        if table:
            tabla(out/(name+'.csv'),table)
    salida(out/'official.json', checks)
    return fields, rows, sites


def make_batch(out, name, w, a, b, exact, old, balanced, logged_inverse=None):
    exigir(w.shape == (3,3) and a.shape == (480,15,15) and b.shape == (480,15,3)
           and exact.shape == old.shape == balanced.shape == (1440,6), 'Trace shape')
    arrays = dict(w=w, a=a, b=b, exact=exact, old=old, balanced=balanced)
    if logged_inverse is not None:
        arrays['inv'] = logged_inverse
    exigir(all(np.isfinite(v).all() for v in arrays.values()), 'Nonfinite inputs')
    np.savez(out/(name+'.npz'), **arrays)
    return huella(b''.join(np.ascontiguousarray(v, dtype='<f8').tobytes() for v in (w,a,b)))


def collect(data, out, batches, original, sites):
    """Read two independent sets of host traces. Keep evidence of endpoint identity."""
    xyz, ids, groups = geometry()
    sources_by_job, manifest = {}, {}
    bridges, transitions, inversion = [], [], []
    (out/'primary').mkdir()
    alt = out/'alternate'
    alt.mkdir()
    other, details, differences = [], [], []
    for system in PLATFORMS:
        archives = original[system]
        with checked_zip(data, 'local-'+system) as z:
            host, report = record(z,'host.json'), record(z,'report.json')
            exigir(host['commit'] == TRIAL and host['reference_commit'] == BASE and
                   host['system'].lower().startswith(system) and
                   set(report) == {c+'/'+n for c in CASES_FULL for n in MODES}, 'Wrong trace run')
            for kind,count in (('ref',20),('now',22)):
                exigir(host[kind]['source']['sha256'] in HASHES[kind], kind+' source')
                check_build(z,kind,count)
            sources_by_job['local-'+system] = dict(cpu=host['cpu'],system=host['system'],commit=TRIAL)
            for case in CASES:
                print('Exact replay',system,case,flush=True)
                fields, traces, hashes, core, _ = inputs(z,host,report,case,xyz)
                label = dict(system=system,case=case,trace_kernel=core)
                for k in PROFILES:
                    bridges.append(dict(**label, series='local', profile=k,
                        old_identical=hashes['reference']==archives[k,case][1],
                        new_identical=hashes['standard']==archives['standard',case][1],
                        old_over=comparar(archives[k,case][0],fields['reference'])['excesos'],
                        new_over=comparar(archives['standard',case][0],fields['standard'])['excesos']))
                for src,dst in (('reference','matched'),('reference','reference-trace'),
                                ('ordered-legacy','ordered-trace'),('matched','balanced-inverse'),
                                ('ordered-legacy','standard'),('matched','ordered-legacy'),
                                ('balanced-inverse','standard')):
                    c = comparar(fields[src],fields[dst])
                    transitions.append(dict(**label,left=src,right=dst,identical=hashes[src]==hashes[dst],
                        over=c['excesos'],passed=c['pasa'], max_disp_m=c['campos']['Disp']['max_abs'],
                        max_stress_MPa=c['campos']['Sigma_ij']['max_abs']))
                q = []
                for trace, old, balanced in TRACE:
                    raw = traces[trace]
                    w,a,v,b,_ = unpack(raw)
                    values, _ = replay(raw,groups)
                    q.append(values)
                    exact, _, logged = values.astype(float)
                    exigir(abs(logged-fields[trace]['Sigma_ij']).max() < 1e-11, 'Projection mismatch')
                    mass = 'inverse' if trace=='reference-trace' else 'ordered'
                    name = '-'.join(('local',system,case,mass))
                    np.save(out/'primary'/f'{system}-{case}-{mass}.npy',exact,allow_pickle=False)
                    sha = make_batch(batches,name,w,a,b,exact,fields[old]['Sigma_ij'],
                                     fields[balanced]['Sigma_ij'],v)
                    manifest[name] = dict(**label,batch='local',mass=mass,input_sha256=sha,
                        logged_old_over=error(exact,fields[old]['Sigma_ij'])['over'],
                        logged_balanced_over=error(exact,fields[balanced]['Sigma_ij'])['over'])
                for s in sites:
                    if (s['system'],s['case']) != (system,case):
                        continue
                    i,j = s['rows'][0]-1, s['component']-1
                    initial = Fraction(float(s['reference']))
                    final = Fraction(float(s['candidate']))
                    logged = Fraction(float(fields['reference-trace']['Sigma_ij'][i,j]))
                    current = Fraction(float(fields['standard']['Sigma_ij'][i,j]))
                    exact, applied, solution = q[0][:,i,j]
                    updated = q[1][0,i,j]
                    terms = dict(old_bridge=logged-initial, old_projection=solution-logged,
                                 product=applied-solution, inverse_construction=exact-applied,
                                 changed_systems=updated-exact, new_recovery=current-updated,
                                 new_bridge=final-current)
                    exigir(sum(terms.values())==final-initial, 'Nonclosing path')
                    inversion.append(dict(**label,profile=s['profile'],tensor=s['tensor'],
                        both_VTK_identical=hashes['reference-trace']==archives[s['profile'],case][1] and
                                           hashes['standard']==archives['standard',case][1],
                        total_MPa=float(final-initial),limit_MPa=s['limit_MPa'],
                        **{k+'_MPa':float(v) for k,v in terms.items()}))
        with checked_zip(data,'migration-'+system) as z, checked_zip(data,'solver-'+system) as base:
            host, report = record(z,'host.json'),record(z,'report.json')
            exigir(host['commit'] == ALT_TRIAL,'Wrong secondary run')
            sources_by_job['migration-'+system] = dict(cpu=host['cpu'],system=host['system'],commit=ALT_TRIAL)
            for case in CASES:
                print('Independent run',system,case,flush=True)
                series(z,base,case,system,groups,xyz,ids=ids,out=alt,
                       rows=other,sites=details,deltas=differences)
                core = report[case+'/old']['kernel']
                label = dict(system=system,case=case,trace_kernel=core)
                endpoints = [z.read(case+'/'+k+'/Results/'+VTK) for k in ('old','current')]
                f,g = [vtk(t,1440,VTK) for t in endpoints]
                for k in PROFILES:
                    bridges.append(dict(**label,series='migration',profile=k,
                        old_identical=huella(endpoints[0])==archives[k,case][1],
                        new_identical=huella(endpoints[1])==archives['standard',case][1],
                        old_over=comparar(archives[k,case][0],f)['excesos'],
                        new_over=comparar(archives['standard',case][0],g)['excesos']))
                for mass,probe in (('inverse','old-probe'),('ordered','new-probe')):
                    name = '-'.join(('migration',system,case,mass))
                    top,w,block = read_block(z.read(case+'/'+probe+'/recovery.bin'))
                    a = np.empty((480,15,15))
                    a[:,:6] = top
                    a[:,6:] = block[:,:135].reshape(480,15,9).transpose(0,2,1)
                    b = np.zeros((480,15,3))
                    b[:,6:] = block[:,135:162].reshape(480,3,9).transpose(0,2,1)
                    old = project(block[:,162:207],w,groups)
                    balanced = project(block[:,207:],w,groups)
                    exact = np.load(alt/f'{system}-{case}-{mass}.npy',allow_pickle=False)
                    sha = make_batch(batches,name,w,a,b,exact,old,balanced)
                    manifest[name] = dict(**label,batch='migration',mass=mass,input_sha256=sha,
                        logged_old_over=error(exact,old)['over'],logged_balanced_over=error(exact,balanced)['over'])
    exigir(len(manifest)==24 and len(inversion)==len(sites), 'Incomplete coverage')
    tabla(alt/'reference.csv',other)
    tabla(alt/'comparisons.csv',differences)
    tabla(out/'endpoint_identity.csv',bridges)
    tabla(out/'native_contrasts.csv',transitions)
    tabla(out/'paths_MPa.csv',inversion)
    salida(out/'trace_hosts.json',sources_by_job)
    salida(out/'batches.json',manifest)
    return manifest


def solve_one(a, b, method):
    """Apply the two experimental factors without modifying the recorded equations."""
    from scipy.linalg.lapack import dgetrf, dgetri, dgesv
    exigir(method in METHODS and a.shape == (15,15) and b.shape == (15,3)
           and np.isfinite(a).all() and np.isfinite(b).all(), 'Local inputs')
    a, b = a.copy(order='F'), b.copy(order='F')
    scale = 1.
    if method.startswith(('scaled-', 'columns-')):
        scale = abs(a[:6,6:]).max()
        exigir(scale > 0, 'Missing stiffness')
        a[:,:6] *= scale
    if method.startswith(('scaled-', 'rows-')):
        rows = abs(a).max(axis=1)
        exigir((rows > 0).all() and np.isfinite(rows).all(), 'Invalid row factors')
        a /= rows[:,None]
        b /= rows[:,None]
    inverse = None
    if method.endswith('inverse'):
        lu,p,info = dgetrf(a)
        exigir(info == 0, 'DGETRF')
        inverse,info = dgetri(lu,p,lwork=15)
        exigir(info == 0, 'DGETRI')
        # Same summation order for both inverse variants. No fused expression.
        x = np.zeros_like(b)
        for k in range(15):
            x += inverse[:,k,None] * b[k,:]
    else:
        _,_,x,info = dgesv(a,b)
        exigir(info == 0, 'DGESV')
    x[:6] *= scale
    exigir(np.isfinite(x).all(), 'Invalid local solution')
    return x, inverse


def replay_methods(batch, groups):
    w,a,b,exact = [batch[k] for k in ('w','a','b','exact')]
    inv = batch['inv'] if 'inv' in batch else None
    result = {}
    for m in METHODS:
        values = np.empty((480,3,15))
        equal = same_bytes = 0
        for i,(mat,rhs) in enumerate(zip(a,b,strict=True)):
            solution, inverse = solve_one(mat,rhs,m)
            values[i] = solution.T
            if inv is not None and m=='inverse':
                equal += int(np.array_equal(inverse,inv[i]))
                same_bytes += int(inverse.tobytes()==inv[i].tobytes())
        observed = project(values,w,groups)
        diff = error(exact,observed)
        difference = abs(observed-exact)
        failure = difference > tolerance(exact)
        exigir(np.count_nonzero(failure) == diff['over'], 'Stress comparison count')
        stats = dict(**diff, stress_sha256=huella(observed.astype('<f8').tobytes()),
                     vs_old_MPa=float(abs(observed-batch['old']).max()),
                     vs_balanced_MPa=float(abs(observed-batch['balanced']).max()),
                     inverse_checked=480 if inv is not None and m=='inverse' else 0,
                     equal_inverses=equal, identical_inverses=same_bytes,
                     row867_22_MPa=float(observed[866,1]),row867_33_MPa=float(observed[866,2]),
                     exact867_22_MPa=float(exact[866,1]),exact867_33_MPa=float(exact[866,2]))
        stats['violations'] = (np.argwhere(failure)+1).tolist()
        result[m] = stats
    return result


def worker(batches, dest):
    import scipy
    import scipy.linalg
    from threadpoolctl import threadpool_info
    libs = []
    for row in threadpool_info():
        if row['user_api']=='blas':
            path = Path(row['filepath'])
            libs.append(dict(sha256=fichero(path),file=path.name,version=row['version'],
                             backend=row['internal_api'],kernel=row.get('architecture'),
                             threads=row['num_threads']))
    exigir(libs and all(v['threads']==1 for v in libs), 'Single numerical thread required')
    groups = geometry()[2]
    results = {}
    for p in sorted(batches.glob('*.npz')):
        with np.load(p,allow_pickle=False) as batch:
            results[p.stem] = replay_methods(batch, groups)
    salida(dest,dict(python=platform.python_version(),system=platform.system(),machine=platform.machine(),
        numpy=np.__version__,scipy=scipy.__version__,libraries=libs,
        requested=os.environ.get('OPENBLAS_CORETYPE','auto'),results=results))


def factors(batches, out, manifest, sandy):
    reports, counts = [], []
    for mode in (('native','sandybridge') if sandy else ('native',)):
        dest = out/(mode+'.json')
        env = dict(os.environ, OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1', OMP_NUM_THREADS='1',
                   GOTO_NUM_THREADS='1', BLIS_NUM_THREADS='1')
        env.pop('OPENBLAS_CORETYPE',None)
        if mode=='sandybridge':
            env['OPENBLAS_CORETYPE']='Sandybridge'
        subprocess.run([sys.executable, str(Path(__file__).resolve()), str(batches),
                        str(dest), '--worker'], env=env, check=True)
        raw = json.loads(dest.read_text())
        if mode=='sandybridge':
            exigir(all(x['backend']=='openblas' and x['kernel']=='Sandybridge'
                       for x in raw['libraries']), 'Sandybridge not selected')
        exigir(set(raw['results']) == set(manifest), 'Batch coverage')
        for k,by_method in raw['results'].items():
            exigir(set(by_method)==set(METHODS),'Method coverage')
            for m,v in by_method.items():
                reports.append(dict(replay=mode,label=k,method=m,**manifest[k],
                                    **{key:x for key,x in v.items() if key!='violations'}))
        for scope in ('all','local','migration'):
            for m in METHODS:
                items = [r for r in reports if r['method']==m and r['replay']==mode and
                         (scope=='all' or r['batch']==scope)]
                counts.append(dict(replay=mode,scope=scope,method=m,batches=len(items),
                    over_batches=sum(r['over']>0 for r in items),over=sum(r['over'] for r in items),
                    values=sum(r['values'] for r in items),max_abs_MPa=max(r['max_abs_MPa'] for r in items),
                    max_ratio=max(r['max_ratio'] for r in items),
                    inverse_checked=sum(r['inverse_checked'] for r in items),
                    equal_inverses=sum(r['equal_inverses'] for r in items),
                    identical_inverses=sum(r['identical_inverses'] for r in items)))
    tabla(out/'factors.csv',reports)
    tabla(out/'totals.csv',counts)
    coverage = []
    # Fix the mapping in advance by test case, never choose the smaller error.
    for k,v in manifest.items():
        if v['batch']!='local':
            continue
        mode = 'native' if v['case']=='auto-blas' else 'sandybridge'
        if mode=='sandybridge' and not sandy:
            continue
        group = {r['method']:r for r in reports if r['replay']==mode and r['label']==k}
        old,now = group['inverse'],group['scaled-direct']
        coverage.append(dict(label=k,source_kernel=v['trace_kernel'],replay=mode,
            checked=old['inverse_checked'],identical=old['identical_inverses'],
            delta_old_MPa=old['vs_old_MPa'],delta_balanced_MPa=now['vs_balanced_MPa'],
            recorded_old_over=v['logged_old_over'],replayed_old_over=old['over'],
            recorded_balanced_over=v['logged_balanced_over'],replayed_balanced_over=now['over']))
    tabla(out/'inverse_check.csv',coverage)
    salida(out/'inverse_check.json',dict(checked=sum(x['checked'] for x in coverage),
        identical=sum(x['identical'] for x in coverage),
        max_old_MPa=max(x['delta_old_MPa'] for x in coverage),
        max_balanced_MPa=max(x['delta_balanced_MPa'] for x in coverage)))
    return [row for row in counts if row['scope']=='all']


def summary(rows, sites, manifest, counts):
    return dict(inputs=sources(), tolerance=TOLERANCE, scope='one step, outside the 109 checks',
        migrations=dict(Counter(r['status'] for r in rows)),
        strict=dict(Counter(r['status'] for r in rows if r['strict'])),
        matched=dict(Counter(r['matched'] for r in rows)),
        matched_strict_identical=sum(r['strict'] and r['matched_identical'] for r in rows),
        locations=sites,batches=len(manifest),unique_inputs=len({r['input_sha256'] for r in manifest.values()}),
        exact_systems=480*len(manifest),native_inverse_over=sum(r['logged_old_over'] for r in manifest.values()),
        native_scaled_solve_over=sum(r['logged_balanced_over'] for r in manifest.values()),replays=counts)


def run(data, out, sandy=False):
    exigir(TOLERANCE == dict(rtol=1e-6,atol=1e-9,max_relative_l2=1e-10), 'Unexpected thresholds')
    out.mkdir(parents=True,exist_ok=False)
    original,rows,sites = archive_checks(data,out)
    with TemporaryDirectory() as tmp:
        manifest = collect(data,out,Path(tmp),original,sites)
        counts = factors(Path(tmp),out,manifest,sandy)
    result = summary(rows,sites,manifest,counts)
    print('Historical comparisons',result['migrations'],'Strict',result['strict'],flush=True)
    result['recorded_inverses'] = json.loads((out/'inverse_check.json').read_text())
    salida(out/'summary.json',result)
    return int(any(r['status']!='passed' or r['matched']!='passed' for r in rows))


if __name__ == '__main__':
    p = ArgumentParser(description=__doc__)
    p.add_argument('data',type=Path)
    p.add_argument('out',type=Path)
    p.add_argument('--also-sandybridge',action='store_true',
                   help='Additional OpenBLAS replay only on compatible x86-64 CPUs supporting AVX')
    p.add_argument('--worker',action='store_true',help='Internal local arithmetic subprocess')
    args = p.parse_args()
    if args.worker:
        worker(args.data,args.out)
    else:
        raise SystemExit(run(args.data,args.out,args.also_sandybridge))
