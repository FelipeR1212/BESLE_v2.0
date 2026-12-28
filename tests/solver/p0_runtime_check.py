"""Separate P0 executable, algorithm and runtime changes on archived Windows runs."""
from argparse import ArgumentParser
from contextlib import ExitStack
from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path, PureWindowsPath
import re
from zipfile import ZipFile

import numpy as np

from acceptance import TOLERANCE
from audit_e945c4c.lectura import exigir, fichero, huella, salida, tabla, vtk
from normal_series import pair
from p0_dispatch_check import log_check, package, sequence, NAMES
from p0_installer_check import FILES, SETUPS, PRODUCTS, THREADS, STRESS, summarize, read_direct
from profile_matrix import record
from reference_intervals import radius

HERE = Path(__file__).resolve().parent
LAB = '3d7c79ee84977df3253b127e12d91ae1d597b2ff'
DLLS = sorted(['libgcc_s_seh-1.dll', 'libgfortran-5.dll', 'libgomp-1.dll',
               'libquadmath-0.dll', 'libstdc++-6.dll'])
ARCHIVES = {'past': 'archive', 'now': 'candidate'}
REQUIRED = {'msmpi.dll', 'libopenblas.dll', 'libgfortran-5.dll'}


def designs(group):
    if group == 'paired':
        for method in ('past', 'now', 'legacy'):
            for bundle in PRODUCTS:
                yield method + '-' + bundle, ('now' if method == 'legacy' else method), bundle, [], method == 'legacy'
    else:
        yield 'base', group, group, [], False
        for i, name in enumerate(DLLS):
            yield 'one-' + str(i), group, group, [name], False
        yield 'all', group, ('past' if group == 'now' else 'now'), [], False


def libraries(inventory, engine, bundle, flipped):
    result = inventory[bundle].copy()
    result['besle.exe'] = inventory[engine]['besle.exe']
    for name in flipped:
        result[name] = inventory['past' if bundle == 'now' else 'now'][name]
    return result


def check_ranks(trace, target, loaded, label):
    ranks = trace['rank_modules']
    exigir(len(ranks) == 2 and trace['exit'] == 0 and 'timeout' not in trace, 'MPI ' + label)
    exigir(REQUIRED.issubset(loaded) and loaded == sorted(set(loaded)), 'Incomplete DLL list')
    for paths in ranks.values():
        names = []
        for path in paths:
            p = PureWindowsPath(path)
            name = p.name.lower()
            origin = ('Windows', 'System32') if name == 'msmpi.dll' else ('rt-scratch', label)
            info = trace['modules'][path]
            exigir(p.is_absolute() and
                   PureWindowsPath(*p.parent.parts[-2:]) == PureWindowsPath(*origin) and
                   info['name'].lower() == name and name in target and info['sha256'] == target[name],
                   'Wrong loaded DLL: ' + path)
            names.append(name)
        exigir(sorted(names) == loaded, 'Incomplete rank inventory ' + label)


def get_series(z, label, row, seen):
    """The runner retains the first complete series for each set of 200 hashes."""
    key = row['duplicate']
    hashes = row['hashes']
    prefix = label + '/Results/'
    exigir(set(hashes) == set(NAMES), 'Incomplete recorded hashes ' + label)
    if key is None:
        return sequence(z, prefix, hashes)
    exigir(key in seen and seen[key][2] == hashes, 'Unverified duplicate ' + label)
    exigir(not any(n.startswith(prefix) and n.endswith('.vtk') for n in z.namelist()),
           'Extra VTKs for duplicate ' + label)
    return seen[key]


def check_packages(d, inventory, lab=LAB):
    systems = []
    for product in PRODUCTS:
        info = d['packages'][product]
        h = info['host']
        dlls = {f['name'].lower(): f['sha256'] for f in h['packaged_dlls']}
        exigir((info['version'], info['installer'], h['binary']['sha256']) == SETUPS[product]
               and h['commit'] == lab and h['system'].startswith('Windows') and info['removed'] is True
               and len(dlls) == len(h['packaged_dlls']) == 20
               and {**dlls, 'besle.exe': h['binary']['sha256']} == inventory[product], 'Installed files')
        systems.append({k: h[k] for k in ('cpu', 'system', 'mpi', 'msmpi', 'msmpi_version')})
    exigir(systems[0] == systems[1], 'Mixed hosts within a job')
    return systems[0]


def read_trial(z, group, inventory, series, trials):
    d = record(z, 'report.json')
    plan = list(designs(group))
    exigir(d['group'] == group and d['differences'] == DLLS and set(d['packages']) == set(PRODUCTS)
           and set(d['cases']) == {v[0] for v in plan}, 'Wrong trial matrix')
    host = check_packages(d, inventory)
    seen = {}
    kernel = d['cases']['past-past']['kernel'] if group == 'paired' else 'Sandybridge'
    for label, exe, bundle, flipped, legacy in plan:
        row = d['cases'][label]
        expected = libraries(inventory, exe, bundle, flipped)
        exigir((row['engine'], row['package'], row['flipped'], row['legacy']) == (exe, bundle, flipped, legacy)
               and row['files'] == expected and row['kernel'] == kernel, 'Unmatched trial ' + label)
        trace = record(z, label + '/runtime.json')
        settings = dict.fromkeys(THREADS, '1')
        settings['MSMPI_PROGRESS_SPIN_LIMIT'] = '16'
        if group != 'paired':
            settings['OPENBLAS_CORETYPE'] = kernel
        if legacy:
            settings.update(BESLE_DRM_MASS='inverse', BESLE_STRESS_RECOVERY='legacy')
        exigir(trace['settings'] == settings and trace['binary']['sha256'] == expected['besle.exe'],
               'Runtime options or executable ' + label)
        expected['msmpi.dll'] = host['msmpi']['sha256']
        check_ranks(trace, expected, row['loaded'], label)
        for name, checksum in FILES.items():
            exigir(huella(z.read(label + '/' + name)) == checksum, 'Input ' + name)
        log = z.read(label + '/BESLE.log').decode('utf8', errors='replace')
        log_check(log, label)
        exigir(re.findall(r'\bCore:\s*([\w-]+)', log) == [kernel, kernel], 'BLAS ' + label)
        if exe == 'now':
            method = 'legacy inverse' if legacy else 'balanced DGESV'
            count = 0 if legacy else 10
            exigir('Stress recovery: ' + method in log and log.count('DRM mass ') == count and
                   log.count('DRM mass ordered solve, n=432 region=') == count, 'Method ' + label)
        seen[label] = get_series(z, label, row, seen)
        key = group + '/' + label
        series[key] = seen[label]
        trials[key] = dict(kernel=kernel, engine=exe, libraries=bundle, changed=flipped, legacy=legacy,
                           loaded=row['loaded'], seconds=trace['seconds'], duplicate=row['duplicate'])
    return host


def collect(stack, data):
    pins = json.loads((HERE/'desktop-artifacts.json').read_text())
    archives = json.loads((HERE/'p0-runtime.json').read_text())
    exigir(set(archives) == {'paired', *PRODUCTS}, 'Wrong lab archives')
    archives.update({k:pins[k] for k in ARCHIVES.values()})
    series, hosts, trials, inventory = {}, {}, {}, {}

    def checked(name):
        source = archives[name]
        path = data/source['name']
        exigir(fichero(path) == source['sha256'], 'Wrong archive ' + name)
        z = stack.enter_context(ZipFile(path))
        exigir(len(z.namelist()) == len(set(z.namelist())), 'Repeated ZIP entry')
        return z

    for product, key in ARCHIVES.items():
        z = checked(key)
        h, series[key], config = package(z, product == 'past')
        setup = huella(z.read('dist/BESLE-2.1.1-Windows-x64-Setup.exe'))
        exigir((h['commit'], setup, h['modules']['besle.exe']) == SETUPS[product] and
               huella(config) == FILES['BESLE.nml'], 'Wrong reference ' + key)
        inventory[product] = {k:v for k,v in h['modules'].items()
                              if k == 'besle.exe' or k.endswith('.dll')}
    past, now = inventory['past'], inventory['now']
    exigir(set(past) == set(now) and sorted(k for k in past if k.endswith('.dll') and
           past[k] != now[k]) == DLLS, 'Unexpected package differences')
    for group in (*PRODUCTS, 'paired'):
        exigir(archives[group]['commit'] == LAB, 'Unexpected lab source')
        hosts[group] = read_trial(checked(group), group, inventory, series, trials)
    return series, dict(hosts=hosts, trials=trials, inventory=inventory, archives=archives)


def add_previous(stack, path, series, info):
    """Extend only the CPU comparison with the earlier installed-program trials."""
    pins = json.loads((HERE/'desktop-artifacts.json').read_text())
    for order in PRODUCTS:
        for engine in PRODUCTS:
            label = order + '/' + engine
            spec = pins[label]
            f = path/spec['name']
            exigir(fichero(f) == spec['sha256'], 'Earlier trial ' + label)
            z = stack.enter_context(ZipFile(f))
            exigir(len(z.namelist()) == len(set(z.namelist())), 'Repeated ZIP entry')
            earlier = {}
            h = read_direct(z, order, engine, earlier)
            expected = dict(info['inventory'][engine])
            expected['msmpi.dll'] = info['hosts']['paired']['msmpi']['sha256']
            exigir(h['mpi'] == info['hosts']['paired']['mpi'] and
                   all(expected[n] == v for n,v in h['modules'].items()), 'Runtime across hosts')
            info['hosts']['previous/'+label] = h
            info['archives']['previous/'+label] = spec
            for mode in ('native', 'fixed'):
                name = label + '/' + mode
                series['previous/' + name] = earlier[name]


def cpu_pairs():
    for engine in PRODUCTS:
        for mode in ('native', 'fixed'):
            previous = ['previous/' + order + '/' + engine + '/' + mode for order in PRODUCTS]
            new = 'paired/' + engine + '-' + engine if mode == 'native' else engine + '/base'
            for left, right in combinations(previous + [new], 2):
                yield 'cross-host ' + mode, left, right


def comparisons():
    yield 'gate', 'archive', 'candidate'
    for group in PRODUCTS:
        for i in range(len(DLLS)):
            yield 'single DLL', group+'/base', group+'/one-'+str(i)
        yield 'whole bundle', group+'/base', group+'/all'
    for mode in ('past', 'now', 'legacy'):
        yield 'whole bundle', 'paired/'+mode+'-past', 'paired/'+mode+'-now'
    for bundle in PRODUCTS:
        historical, replay, standard = ['paired/'+m+'-'+bundle for m in ('past', 'legacy', 'now')]
        yield 'executables', historical, standard
        yield 'historical settings', historical, replay
        yield 'methods', replay, standard
    for a, b in [('past/base','now/all'), ('past/all','now/base')]:
        yield 'separate hosts', a, b
    for name in ('archive', 'candidate'):
        for test in ('paired/past-past', 'paired/now-now', 'paired/legacy-now', 'past/base', 'now/base'):
            yield 'reference', name, test


def read_step(series, step):
    """Identical sequences can share a storage location only after hash verification."""
    name = f'Results_{step}.vtk'
    fields, ids, parsed, checked = {}, {}, {}, {}
    for key, (z, prefix, hashes) in series.items():
        loc = (z, prefix)
        if loc not in checked:
            raw = z.read(prefix + name)
            checked[loc] = (huella(raw), raw)
        digest, raw = checked[loc]
        exigir(hashes is None or hashes[name] == digest, 'Output checksum ' + key + '/' + name)
        if digest not in parsed:
            parsed[digest] = vtk(raw, 1440, name)
        fields[key], ids[key] = parsed[digest], digest
    return fields, ids


def stress_intervals(rows, plan):
    """Count a VTK position only once across pairs within a three-host trial."""
    groups = {}
    for mode in ('native', 'fixed'):
        for engine in PRODUCTS:
            labels = [a+' vs '+b for kind, a, b in plan
                      if kind == 'cross-host '+mode and a.split('/')[2] == engine]
            if labels:
                exigir(len(set(labels)) == 3, 'Incomplete three-host coverage')
                groups[engine+'/'+mode] = labels
    by_pair = {a+' vs '+b: set() for _, a, b in plan}
    for row in rows:
        x, y = (Fraction(float(row[key])) for key in ('reference', 'measured'))
        gap = abs(x-y) - radius(x) - radius(y)
        row.update(gap_MPa=float(gap), disjoint=gap > 0)
        if gap > 0:
            by_pair[row['pair']].add((row['step'], row['row'], row['component']))
    combinations = {}
    for name, labels in groups.items():
        positions = sorted(set().union(*(by_pair[k] for k in labels)))
        combinations[name] = dict(pairs=labels, count=len(positions), positions=positions)
    return dict(disjoint_per_pair={k:len(v) for k,v in by_pair.items()}, host_groups=combinations)


def run(data, output, previous=None):
    plan = list(comparisons())
    rows, mismatches = [], []
    with ExitStack() as stack:
        series, info = collect(stack, data)
        if previous is not None:
            add_previous(stack, previous, series, info)
            plan.extend(cpu_pairs())
        exigir(len(series) == (22 if previous is None else 30) and
               set(series) == {k for _, a, b in plan for k in (a, b)}, 'Series coverage')
        exigir(len({(a,b) for _,a,b in plan}) == len(plan), 'Duplicate comparison')
        for step in range(1,201):
            fields, digests = read_step(series, step)
            cache = {}
            for kind, a, b in plan:
                k = (digests[a], digests[b])
                if k not in cache:
                    pair(rows, '', step, fields[a], fields[b])
                    cache[k] = rows.pop()
                label = a + ' vs ' + b
                r = dict(cache[k], pair=label, kind=kind, identical=k[0] == k[1])
                rows.append(r)
                if r['excess']:
                    x, y = [fields[s]['Sigma_ij'] for s in (a,b)]
                    delta = abs(x-y)
                    failed = np.argwhere(delta > TOLERANCE['atol'] + TOLERANCE['rtol'] * abs(x))
                    exigir(len(failed) == r['Sigma_ij_excess'], 'Stress coverage')
                    for i, j in failed:
                        mismatches.append(dict(pair=label, step=step, row=int(i)+1, component=STRESS[j],
                                               reference=x[i,j], measured=y[i,j], absolute=delta[i,j]))
    intervals = stress_intervals(mismatches, plan)
    summary = summarize(rows)
    for kind, a, b in plan:
        result = summary[a + ' vs ' + b]
        result['kind'] = kind
        if kind in ('single DLL', 'whole bundle'):
            left, right = (info['trials'][k] for k in (a,b))
            changed = right['changed'] if kind == 'single DLL' else DLLS
            result['interchanged'] = changed
            result['observed_on_both'] = sorted(set(left['loaded']) & set(right['loaded']) & set(changed))
        print(kind, a, 'vs', b, result['passed'], 'passed,', result['identical'],
              'identical,', result['excess'], 'violations')
    output.mkdir(parents=True, exist_ok=False)
    tabla(output/'steps.csv', rows)
    if mismatches:
        tabla(output/'stress.csv', mismatches)
    salida(output/'intervals.json', intervals)
    salida(output/'sources.json', info)
    salida(output/'summary.json', summary)
    return int(any(r['passed'] != 200 or r['global_L2'] > TOLERANCE['max_relative_l2']
                   for r in summary.values()))


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('data', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--previous', type=Path, help='Four earlier installer trial ZIPs')
    raise SystemExit(run(**vars(parser.parse_args())))
