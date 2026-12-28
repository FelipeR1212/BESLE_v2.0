"""Offline P0 comparisons of two pinned installers, with unchanged acceptance limits."""
from argparse import ArgumentParser
from contextlib import ExitStack
from fractions import Fraction
import json
import math
from pathlib import Path
import re
from zipfile import ZipFile

import numpy as np

from acceptance import TOLERANCE
from audit_e945c4c.lectura import exigir, fichero, huella, salida, tabla, vtk
from desktop_evidence import run as check_desktop, MODES, csv_rows, PIN
from normal_series import pair
from p0_dispatch_check import package, log_check, sequence
from profile_matrix import record
from reference_intervals import location_gaps

OLD = 'f338c966fc9357b2915934f80e24dcbf901d646a'
NEW = 'f4357227fb406e251fdd1fa44f313f062b96928c'
SETUPS = {
    'past': (OLD, '95f660517860ca9f92dcda9cc404902fabea0e0f6cf0aa4516fe66b3ce67f8f8',
             '27d3890ac69b0a849f9e52612e99d49fa4294fcf8f27333bf62f8d01f4fb6fac'),
    'now': (NEW, 'ccaac8f6db370adf8df9ef914d32f0166922878d708c22504acb02d4e41d562c',
            'b9f2c66a115379c9e4e17ea732e41ef7420633bfac7b4677cba16cd1bb5bfb54'),
}
FILES = {
    'BESLE.nml': 'd48ca3a24702bdf5378b56ffb375f1cebe861d0c69dfb36954c9020168c33221',
    'Mesh/Box/Transient.dat': 'c300e2e20c144ce14eb0310f7a04ac84d036b131a3499ae03de859521a8bae7c',
    'Material/Data/Isotropic/Material_9.dat': '6aded2af3a8da16987a5ca3b5a1cadf4ff3566f5549523034b4f19b6e6e2df71',
}
BLAS = '4b5cbee2aba54a599a031023dcc0d99ebd24988954fe094cf59ed76c004781f6'
CASES = {
    'native': {}, 'repeat': {}, 'fixed': {'OPENBLAS_CORETYPE': 'Sandybridge'},
    'legacy': {'BESLE_STRESS_RECOVERY': 'legacy', 'BESLE_DRM_MASS': 'inverse'},
    'stress': {'BESLE_DRM_MASS': 'inverse'}, 'mass': {'BESLE_STRESS_RECOVERY': 'legacy'},
}


HERE = Path(__file__).resolve().parent
PAIRED = '6e85800d1228df4bdd89c2a5a29de71cf3856181'
THREADS = {'OMP_NUM_THREADS', 'GOTO_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'}
PRODUCTS = ('past', 'now')
DIRECT = ('native', 'repeat', 'fixed')
STRESS = ('11', '22', '33', '23', '13', '12')
TERMS = {'archive_to_past': ('archive', 'past/native'),
         'past_to_current_legacy': ('past/native', 'now/legacy'),
         'stress_at_inverse': ('now/legacy', 'now/stress'),
         'mass_at_balanced': ('now/stress', 'now/native'),
         'mass_at_legacy': ('now/legacy', 'now/mass'),
         'stress_at_ordered': ('now/mass', 'now/native'),
         'current_to_package': ('now/native', 'candidate')}


def decomposition(x):
    """Use exact differences of stored binary64 values in both orders."""
    values = {k: Fraction(float(v)) for k, v in x.items()}
    t = {name: values[right] - values[left] for name, (left, right) in TERMS.items()}
    outside = t['archive_to_past'] + t['past_to_current_legacy'] + t['current_to_package']
    actual = values['candidate'] - values['archive']
    exigir(outside + t['stress_at_inverse'] + t['mass_at_balanced'] == actual and
           outside + t['mass_at_legacy'] + t['stress_at_ordered'] == actual, 'Exact path mismatch')
    return dict(t, total=actual)


def read_direct(z, order, product, series):
    d = record(z, 'report.json')
    commit, setup, engine = SETUPS[product]
    host = d['host']
    modes = DIRECT if product == 'past' else tuple(CASES)
    exigir(d['version'] == commit and d['setup'] == setup and d['order'] == order and d['removed'] is True and
           set(d['cases']) == set(modes) and host['commit'] == PAIRED and host['system'].startswith('Windows')
           and host['binary']['sha256'] == engine, 'Wrong product or incomplete series')
    installed = {item['name'].lower(): item['sha256'] for item in host['packaged_dlls']}
    installed['msmpi.dll'] = host['msmpi']['sha256']
    exigir(installed['libopenblas.dll'] == BLAS, 'Wrong BLAS')
    traces = []
    native = d['cases']['native']['kernel']
    for mode, result in d['cases'].items():
        prefix = mode + '/'
        want = 'Sandybridge' if mode == 'fixed' else native
        runtime = record(z, prefix + 'runtime.json')
        settings = {k:'1' for k in THREADS}
        settings.update(CASES[mode], MSMPI_PROGRESS_SPIN_LIMIT='16')
        exigir(runtime['settings'] == settings and runtime['exit'] == 0 and len(runtime['rank_modules']) == 2
               and runtime['binary'] == host['binary'] and runtime['seconds'] == result['seconds'],
               'Wrong execution settings ' + prefix)
        for rank in runtime['rank_modules'].values():
            modules = [runtime['modules'][path] for path in rank]
            libraries = {m['name'].lower(): m['sha256'] for m in modules}
            exigir(len(libraries) == len(modules) and 'libopenblas.dll' in libraries and
                   'msmpi.dll' in libraries and all(installed[k] == h for k, h in libraries.items()),
                   'Installed/loaded DLL mismatch')
            traces.append(libraries)
        for name, digest in FILES.items():
            exigir(huella(z.read(prefix + name)) == digest, 'Input ' + name)
        log = z.read(prefix+'BESLE.log').decode('utf8', errors='replace')
        log_check(log, prefix)
        exigir(result['kernel'] == want and re.findall(r'\bCore:\s*([\w-]+)', log) == [want, want], 'Kernel')
        if product == 'now':
            style = 'legacy inverse' if mode in ('legacy', 'mass') else 'balanced DGESV'
            n = 0 if mode in ('legacy', 'stress') else 10
            exigir('Stress recovery: ' + style in log and log.count('DRM mass ') == n
                   and log.count('DRM mass ordered solve, n=432 region=') == n, 'Method')
        series[order + '/' + product + '/' + mode] = sequence(z, prefix+'Results/', result['hashes'])
    exigir(all(t == traces[0] for t in traces), 'Loaded DLLs differ')
    return dict(cpu=host['cpu'].strip(), os=host['system'], mpi=host['mpi'], modules=traces[0], native=native)


def read_desktop(z, label, series):
    info = check_desktop(Path(z.filename), True)
    for key in MODES:
        root = 'desktop-series/' + key + '/'
        raw = z.read(root + 'BESLE-used.nml')
        exigir(raw == z.read('desktop-evidence/' + key + '-used.nml'), 'NML')
        log = z.read(root + 'BESLE.log').decode('utf-16')
        log_check(log, label)
        for source, part in [('numerical-profile.json', 'profile.json'), ('run_parameters.txt', 'parameters.txt')]:
            exigir(z.read(root+'Results/'+source) == z.read('desktop-evidence/'+key+'-'+part), 'Effective run')
        rows = csv_rows(z.read('desktop-evidence/' + key + '-vtk.csv'))
        hashes = {f"Results_{r['step']}.vtk":r['sha256'].lower() for r in rows}
        series[label+'/'+key] = sequence(z, root+'Results/', hashes)
    return info


def plan():
    pairs = [('archive', 'candidate')]
    for order in PRODUCTS:
        def spec(a, b):
            pairs.append(tuple(order+'/'+v if '/' in v else v for v in (a, b)))
        for a, b in [('archive', 'past/native'), ('archive', 'past/fixed'),
                     ('candidate', 'now/native'), ('candidate', 'now/fixed'),
                     ('past/native', 'now/native'), ('past/fixed', 'now/fixed'),
                     ('past/native', 'now/legacy'), ('now/legacy', 'now/native'),
                     ('now/legacy', 'now/stress'), ('now/mass', 'now/native'),
                     ('now/legacy', 'now/mass'), ('now/stress', 'now/native')]:
            spec(a,b)
        for mode in ('native','fixed','legacy','mass','stress'):
            spec('archive', 'now/' + mode)
        for product in PRODUCTS:
            spec(product+'/native', product+'/repeat')
            spec(product+'/native', product+'/fixed')
    for product in PRODUCTS:
        for mode in (DIRECT if product == 'past' else tuple(CASES)):
            pairs.append(('past/'+product+'/'+mode, 'now/'+product+'/'+mode))
    for label in ('server1', 'server2'):
        pairs.extend([('candidate', label+'/normal'), ('candidate', label+'/mitad'),
                      ('archive', label+'/normal'), (label+'/normal', label+'/mitad'),
                      ('past/now/fixed', label+'/mitad'), ('now/now/fixed', label+'/mitad')])
    pairs.extend(('server1/'+key, 'server2/'+key) for key in MODES)
    exigir(len(set(pairs)) == len(pairs), 'Duplicate contrast')
    return pairs


def sample(series, step):
    name = f'Results_{step}.vtk'
    result, ids, cache = {}, {}, {}
    for key, (z, prefix, hashes) in series.items():
        raw = z.read(prefix + name)
        digest = huella(raw)
        if hashes is not None:
            exigir(digest == hashes[name], 'Unexpected digest ' + key + ' ' + name)
        if digest not in cache:
            cache[digest] = vtk(raw, 1440, name)
        result[key] = cache[digest]
        ids[key] = digest
    return result, ids


def at_sites(step, fields, details):
    a, b = (fields[k]['Sigma_ij'] for k in ('archive', 'candidate'))
    radius = TOLERANCE['atol'] + TOLERANCE['rtol'] * abs(a)
    bad = np.argwhere(abs(b-a) > radius)
    for i, j in bad:
        for order in PRODUCTS:
            v = {'archive': a[i,j], 'candidate': b[i,j]}
            for product in PRODUCTS:
                for mode in (DIRECT if product == 'past' else tuple(CASES)):
                    key = product+'/'+mode
                    v[key] = fields[order+'/'+key]['Sigma_ij'][i,j]
            d = decomposition(v)
            r = Fraction(float(radius[i,j]))
            row = dict(order=order, step=step, vtk_row=int(i)+1, component=STRESS[j],
                       margin_MPa=float(r), archive_MPa=float(a[i,j]), candidate_MPa=float(b[i,j]))
            for k, value in d.items():
                row[k+'_MPa'] = float(value)
                row[k+'_over'] = bool(abs(value) > r)
            for k in ('past/native', 'past/repeat', 'past/fixed', 'now/legacy', 'now/native',
                      'now/mass', 'now/stress', 'now/fixed'):
                row[k+'_vs_archive_over'] = bool(abs(v[k]-v['archive']) > float(r))
            details.append(row)
    return len(bad)


def summarize(rows):
    parts = {}
    for row in rows:
        parts.setdefault(row['pair'], []).append(row)
    result = {}
    for label, group in parts.items():
        exigir([r['step'] for r in group] == list(range(1,201)), 'Incomplete comparisons')
        result[label] = dict(passed=sum(r['passed'] for r in group),
                             identical=sum(r['identical'] for r in group),
                             failures=[r['step'] for r in group if not r['passed']],
                             excess=sum(r['excess'] for r in group),
                             max_L2=max(r['L2'] for r in group),
                             global_L2=math.sqrt(math.fsum(r['err2'] for r in group) /
                                                 math.fsum(r['ref2'] for r in group)),
                             **{k:sum(r[k] for r in group) for k in group[0] if k.endswith('_excess')})
    return result


def collect(stack, data):
    pins = json.loads((HERE/'desktop-artifacts.json').read_text())
    sources, hosts, batches = {}, {}, {}
    for label, item in pins.items():
        path = data/item['name']
        exigir(fichero(path) == item['sha256'], 'Archive mismatch ' + label)
        z = stack.enter_context(ZipFile(path))
        exigir(len(z.namelist()) == len(set(z.namelist())), 'Duplicate path')
        if label == 'arm':
            env = record(z, 'environment.json')
            run = record(z, 'prerequisite.json')
            exigir(env['cpu_architecture'] == 12 and env['commit'] == NEW and env['installer_sha256'] == PIN['installer']
                   and run['status'] == 'unsupported_missing_mpi' and run['application_installed'] is False
                   and run['simulation_ran'] is False, 'ARM test state')
            hosts[label] = dict(environment=env, outcome=run)
        elif label in ('archive', 'candidate'):
            header, sequence_data, config = package(z, label=='archive')
            exigir(huella(config) == FILES['BESLE.nml'] and header['commit'] == (OLD if label=='archive' else NEW)
                   and header['modules']['besle.exe'] == SETUPS['past' if label=='archive' else 'now'][2],
                   'Wrong P0 package')
            hosts[label], sources[label] = header, sequence_data
        elif label in ('server1', 'server2'):
            hosts[label] = read_desktop(z, label, sources)
        else:
            order, product = label.split('/')
            batches[label] = read_direct(z, order, product, sources)
    for order in PRODUCTS:
        a, b = [batches[order+'/'+product] for product in PRODUCTS]
        old_libs, new_libs = a.pop('modules'), b.pop('modules')
        exigir(a == b, order + ' trials must share the host, MPI and native kernel')
        exigir(old_libs.keys() == new_libs.keys(), 'Unexpected module inventory')
        changes = sorted(k for k in old_libs if old_libs[k] != new_libs[k])
        exigir(changes == ['libgfortran-5.dll', 'libgomp-1.dll'], 'Unexpected runtime variation')
        for libs, owner in ((old_libs, 'archive'), (new_libs, 'candidate')):
            for name, value in libs.items():
                if name != 'msmpi.dll':
                    exigir(hosts[owner]['modules'][name] == value, 'Unpinned runtime ' + name)
        hosts[order] = dict(a, history_dlls=old_libs, current_dlls=new_libs, changed_dlls=changes)
    exigir(set(hosts) == {'archive', 'candidate', 'server1', 'server2', 'arm', *PRODUCTS}
           and len(sources) == 26 and {k for p in plan() for k in p} == set(sources), 'Incomplete data')
    return hosts, sources


def run(data, output):
    rows, details, site_sets, intervals = [], [], {}, []
    comparisons = plan()
    with ExitStack() as stack:
        hosts, sources = collect(stack, data)
        for step in range(1,201):
            fields, ids = sample(sources, step)
            count = at_sites(step, fields, details)
            # A positive gap rules out meeting both directional reference limits
            # simultaneously at that position. This does not select a new limit.
            for a, b in [('archive', 'candidate'), ('now/past/native', 'now/now/native'),
                         ('past/past/native', 'now/past/native')]:
                for info in location_gaps(fields[a],fields[b]):
                    intervals.append(dict(left_series=a, right_series=b, step=step, **info))
            for index, (a,b) in enumerate(comparisons):
                key = a + ' vs ' + b
                pair(rows, key, step, fields[a], fields[b])
                result = rows[-1]
                result.update(identical=ids[a] == ids[b])
                if index == 0:
                    exigir(result['excess'] == count, 'Unexpected non-stress archive differences')
                if result['excess']:
                    left, right = (fields[q]['Sigma_ij'] for q in (a,b))
                    failed = np.argwhere(abs(right-left) > TOLERANCE['atol'] + TOLERANCE['rtol']*abs(left))
                    exigir(len(failed) == result['Sigma_ij_excess'], 'Stress count mismatch')
                    site_sets.setdefault(key,set()).update((step,int(i)+1,int(j)+1) for i,j in failed)
    summary = summarize(rows)
    reference = site_sets['archive vs candidate']
    for label, values in summary.items():
        found = site_sets.get(label,set())
        values.update(common_stress_sites=len(found & reference), other_stress_sites=len(found - reference))
    sites = {}
    for order in PRODUCTS:
        data_rows = [r for r in details if r['order'] == order]
        exigir(len(data_rows) == len(reference), 'Site coverage')
        sites[order] = {key: sum(r[key] for r in data_rows) for key in data_rows[0] if key.endswith('_over')}
    output.mkdir(parents=True,exist_ok=False)
    tabla(output/'steps.csv',rows)
    tabla(output/'sites.csv',details)
    tabla(output/'intervals.csv',intervals)
    salida(output/'hosts.json',hosts)
    salida(output/'terms.json',sites)
    salida(output/'summary.json',summary)
    for k, r in summary.items():
        print(k, r['passed'], 'of 200,', r['excess'], 'excess,', r['identical'], 'byte identical')
    return int(any(r['passed'] != 200 or r['global_L2'] > TOLERANCE['max_relative_l2']
                   for r in summary.values()))


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('data', type=Path)
    parser.add_argument('output', type=Path)
    raise SystemExit(run(**vars(parser.parse_args())))
