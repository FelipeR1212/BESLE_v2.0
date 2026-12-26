"""Compare the saved BESLE profiles without rerunning a solver or changing acceptance.

Use Python 3.12 with NumPy. Supply a folder of Actions ZIPs named
<artifact-id>-<name>.zip for a single build and a separate output folder.
Include the original historico.zip to measure the legacy P0 deltas. The
solver-linux rerun must have an identical binary to the Linux control.
"""
from argparse import ArgumentParser
from contextlib import ExitStack
from itertools import combinations
import json
import math
from pathlib import Path
import re
from zipfile import ZipFile

import numpy as np

from audit_e945c4c.lectura import SOL, comparar, exigir, huella, normalizar, tabla, vtk


def record(archive, path):
    return json.loads(archive.read(path))


def method(z, prefix, case, label, methods, *, ordered=False):
    raw = z.read(prefix+'BESLE.log')
    log = raw.decode('utf-16' if raw.startswith(b'\xff\xfe') else 'utf8', errors='replace')
    solves = re.findall(r'DRM mass (ordered|transpose) solve, n=(\d+) region=(\d+)', log)
    expected = '1728' if case == 'transient_17280' else '432'
    kernels = sorted(set(re.findall(r'\bCore:\s*([\w-]+)', log)))
    exigir(len(solves) == log.count('DRM mass ') == 10 and len({s[0] for s in solves}) == 1 and
           (not ordered or solves[0][0] == 'ordered') and
           {s[1] for s in solves} == {expected} and sorted(int(s[2]) for s in solves) == list(range(1,11))
           and 'Stress recovery: balanced DGESV' in log and 'TOTAL PROCESSING TIME' in log and
           len(kernels) == 1 and 'BESLE ABORTED' not in log, (case,label,'methods'))
    methods.append(dict(case=case, series=label, mass=solves[0][0], n=int(expected), regions=len(solves),
                        kernel=kernels[0], archive=Path(z.filename).name, log_sha256=huella(raw)))


def paired_bar(z, n, windows, binary):
    """Check the two local runs independently before adding cross-host pairs."""
    case = 'transient_17280'
    folders = [f'{key}/{case}/' for key in ('controlled','standard')]
    for name in ('BESLE.nml', 'Mesh/Box/Bar.dat', 'Material/Data/Isotropic/Material_9.dat'):
        exigir(z.read(folders[0]+name) == z.read(folders[1]+name), (case, name, 'changed input'))
    for prefix, profile in zip(folders, ('Reproducible','Standard')):
        trace = record(z, prefix+'runtime.json')
        metric = record(z, prefix+'metrics.json')
        exigir(trace['binary']['sha256'] == binary and trace['exit'] == 0 and
               'timeout' not in trace and len(trace['rank_modules']) == n and
               metric['ranks'] == n and metric['steps'] == 1 and metric['DOF'] == 17280,
               (prefix, 'runtime or size'))
        info = []
        method(z, prefix, case, profile, info, ordered=True)
        kernel = info[0]['kernel']
        exigir(profile == 'Standard' or kernel == 'Sandybridge', (prefix, 'fixed kernel'))
        if windows:
            data = record(z, prefix+'Results/numerical-profile.json')
            exigir(data['profile'] == profile and data['mpi_processes'] == n and
                   data['observed_kernels'] == [kernel] and data['executable_sha256'].lower() == binary and
                   data['drm_mass_solves'] == data['drm_ordered_solves'] == 10, (prefix, 'launcher'))
        else:
            settings = trace['settings']
            fixed = ('Sandybridge','balanced','ordered') if profile == 'Reproducible' else (None,)*3
            keys = ('OPENBLAS_CORETYPE','BESLE_STRESS_RECOVERY','BESLE_DRM_MASS')
            exigir(tuple(settings.get(k) for k in keys) == fixed, (prefix, 'environment'))
    saved = record(z, 'bar-standard-vs-fixed.json')
    data = [vtk(z.read(p+'Results/Results.vtk'), 5760, 'Results.vtk') for p in folders]
    check = comparar(*data)
    exigir(saved['files'] == 1 and saved['tokens'] == check['total'] and not saved['structural_errors']
           and saved['violations'] == check['excesos'] and
           saved['status'] == ('passed' if check['pasa'] else 'failed'), (case, 'recorded comparison'))


def input_files(z, prefix, case, names, inputs):
    for name in names:
        h = huella(normalizar(z.read(prefix+name)))
        key = case+'/'+Path(name).name
        exigir(inputs.setdefault(key, h) == h, (key, 'input data mismatch'))


def check_series(label, sources, points, steps, out, *, numbered=False):
    """Sources map a label to (archive, results prefix, optional P3 manifest)."""
    pairs = list(combinations(sources, 2))
    metrics = {p: [] for p in pairs}
    files, rows, differences = [], [], []
    names = (['Results.vtk'] if steps == 1 and not numbered else
             [f'Results_{i}.vtk' for i in range(1, steps+1)])
    for key, (z, prefix, manifest) in sources.items():
        found = [x[len(prefix):] for x in z.namelist() if x.startswith(prefix) and x.endswith('.vtk')]
        exigir(sorted(found) == sorted(names), (label, key, 'VTK inventory'))
        if manifest is not None:
            exigir([v['step'] for v in manifest] == list(range(1, steps+1)), (key, 'P3 steps'))
    for i, name in enumerate(names, 1):
        cache, data, results = {}, {}, {}
        for key, (z, prefix, manifest) in sources.items():
            raw = z.read(prefix+name)
            digest = huella(raw)
            item = manifest[i-1] if manifest is not None else None
            if item is not None:
                exigir(item['sha256'] == digest and item['solver'] == 'frontal' and
                       0 <= item['backward_error'] < math.inf, (key, i, 'P3 identity'))
            if digest not in cache:
                cache[digest] = vtk(raw, points, name, item)
            data[key] = cache[digest]
            files.append(dict(series=key, step=i, archive=Path(z.filename).name, file=prefix+name,
                              sha256=digest, backward_error=item['backward_error'] if item else ''))
        for left, right in pairs:
            alias = id(data[left]), id(data[right])
            if alias not in results:
                results[alias] = comparar(data[left], data[right])
            row = results[alias]
            if label == 'transient_17280' and row['excesos']:
                for k in SOL + ('POINTS',):
                    x, y = data[left][k], data[right][k]
                    limit = 1.e-9 + 1.e-6 * abs(x)
                    for j, c in zip(*np.where(abs(y-x) > limit)):
                        pos = data[left]['POINTS'][j] - data[left]['Disp'][j]
                        differences.append(dict(reference=left, candidate=right, field=k, row=int(j)+1,
                                                component=int(c)+1, before=x[j,c], after=y[j,c],
                                                limit=limit[j,c], delta=y[j,c]-x[j,c],
                                                initial_x=pos[0], initial_y=pos[1], initial_z=pos[2]))
            metrics[left, right].append(row)
            rows.append(dict(reference=left, candidate=right, step=i, violations=row['excesos'],
                             relative_l2=row['L2'], passed=row['pasa'],
                             **{field+'_count': sum(row['campos'][field]['excesos']) for field in SOL},
                             **{field+'_l2': row['campos'][field]['L2_rel'] for field in SOL}))
    summary = []
    for (left, right), series in metrics.items():
        summary.append(dict(case=label, reference=left, candidate=right, steps=steps,
                            numbers=sum(r['total'] for r in series), violations=sum(r['excesos'] for r in series),
                            max_l2=max(r['L2'] for r in series),
                            failed_steps=','.join(str(i) for i, r in enumerate(series, 1) if not r['pasa']),
                            passed=all(r['pasa'] for r in series)))
    tabla(out / (label+'_files.csv'), files)
    tabla(out / (label+'_steps.csv'), rows)
    tabla(out / (label+'_pairs.csv'), summary)
    if differences:
        tabla(out / (label+'_locations.csv'), differences)
    print(label, sum(r['passed'] for r in summary), '/', len(summary), flush=True)
    return summary


def run(data, out, *, paired=False):
    out.mkdir(parents=True, exist_ok=True)
    with ExitStack() as stack:
        def archive(key):
            path, = data.glob('*-'+key+'.zip')
            return stack.enter_context(ZipFile(path))

        package = archive('besle-2.1.1-windows-x64')
        pkg = 'packaging-tests/'
        hosts, inputs, history, general, methods, p0 = [], {}, {}, {}, [], {}
        suites = {k: {} for k in ('P1A','P1B','P2A','P2B','half-auto','half-fixed')}
        cases = {'groups_50': (1152,50), 'static_shear_supported': (576,1), 'transient_17280': (5760,1)}
        fixed = {k: {} for k in cases}
        automatic = {}
        pin = None
        for n in (2,4,8):
            for os in 'LW':
                label = f'{os}{n}'
                win = os == 'W'
                test = archive(('phase4-installed-' if win else 'controlled-linux-')+str(n))
                ctrl = archive(('phase3-windows-' if win else 'controls-linux-')+str(n))
                gen = ctrl if win else archive('general-linux'+('' if n == 8 else '-'+str(n)))
                genprefix = 'P3/' if win else ''
                pr = record(test, 'host.json')
                report = record(ctrl, 'summary.json')
                identity = record(test,'phase3.json') if win else None
                exigir(pr['commit'] == report['host']['commit'] and not report['errors'] and
                       report['ranks'] == n, (label,'control build'))
                if win:
                    if pin is None:
                        pin = identity
                    exigir(identity == pin == record(ctrl,'phase3.json') and
                           pin['binary'].lower() == pr['binary']['sha256'] == report['host']['binary']['sha256'],
                           (label,'installed build'))
                    negative = record(test,'error-path/negative.json')
                    exigir(negative['check_passed'] and negative['exit'] != 0 and negative['infog1'] < 0
                           and not negative['vtk'] and not negative['false_success'] and
                           negative['binary'] == pin['binary'].lower(), (label,'negative'))
                else:
                    env = gen.read('environment.txt').decode()
                    exigir('commit='+pr['commit'] in env and 'solver=frontal' in env and
                           'MPI processes='+str(n) in env, label)
                hosts.append(dict(series=label, commit=pr['commit'], host=pr['cpu'],
                                  executable=pr['binary']['sha256'], face_host=report['host']['cpu'],
                                  automatic=report['cases']['half-auto']['kernels'][0]))
                for case in suites:
                    exigir(report['cases'][case]['status'] == 'passed', (case,label))
                    suites[case][label] = ctrl, case+'/Results/', None
                    if case.startswith('half'):
                        method(ctrl, case+'/', case, label, methods, ordered=paired)
                input_files(gen, genprefix+'Mesh/General/', 'P3',
                            ['Meshes/DAT/Input_data.dat', 'BCs/BCs_DAT/BCs_1.dat', 'BCs/BCs_DAT/BCs_2.dat'], inputs)
                for case, names in {
                    'transient_17280': ['Mesh/Box/Bar.dat','Material/Data/Isotropic/Material_9.dat'],
                    'static_shear_supported': ['Mesh/Tests/cube.dat','Material/Data/Isotropic/Material_7.dat'],
                    'groups_50': ['Mesh/Model.dat','Groups/BCs_1.dat','Groups/BCs_2.dat','Material/Test/List_Mat.dat',
                                  'Material/Test/Mat_0.dat','Material/Test/Mat_1.dat']
                }.items():
                    input_files(test, 'controlled/'+case+'/', case, names, inputs)
                general[label] = gen, genprefix+'Results/', record(gen, genprefix+'steps.json')
                log = gen.read(genprefix+'BESLE.log').decode()
                exigir('TOTAL PROCESSING TIME' in log and 'BESLE ABORTED' not in log and
                       'Static solver: frontal LU' in log and
                       [int(m) for m in re.findall(r'Frontal verified load\s+(\d+)',log)] == list(range(1,51)),
                       (label,'frontal solve'))
                for case in cases:
                    fixed[case][label] = test, 'controlled/'+case+'/Results/', None
                if paired:
                    paired_bar(test, n, win, pr['binary']['sha256'])
                    automatic[label+'-auto'] = test, 'standard/transient_17280/Results/', None
                p0[label] = test, ('p0-fixed/' if win else 'balanced-fixed/Results/'), None
                if n == 2:
                    p0[label+'-auto'] = test, ('p0-standard/' if win else 'standard-auto/Results/'), None
                if label == 'L8':
                    p0['L8-reuse'] = test, 'balanced-shared/Results/', None
                # Normalize only MPI count and line endings for the input comparison.
                for case, z, folder in [('P3',gen,genprefix), ('P0',test,'p0-fixed/' if win else 'balanced-fixed/'),
                                        *((key,ctrl,key+'/') for key in suites),
                                        *((key,test,'controlled/'+key+'/') for key in cases)]:
                    raw = normalizar(z.read(folder+'BESLE.nml'))
                    exigir(int(re.search(rb'mpi_processes\s*=\s*(\d+)',raw)[1]) == n, (label,case))
                    h = huella(re.sub(rb'mpi_processes\s*=\s*\d+', b'mpi_processes = N',raw))
                    exigir(inputs.setdefault(case,h) == h, (case,label,'input mismatch'))
        exigir(len({h['commit'] for h in hosts}|{pin['commit']}) == 1 and
               record(package,pkg+'reference/summary.json')['binary_sha256'] == pin['binary'].lower(),
               'Mixed builds or packages')
        linux = archive('solver-linux')
        direct = record(linux,'reference/runtime.json')['host']
        exigir({h['executable'] for h in hosts if h['series'].startswith('L')} ==
               {direct['binary']['sha256']} == {record(linux,'reference/summary.json')['binary_sha256']},
               'Mixed Linux binaries')
        hosts.append(dict(series='L-standard', commit=direct['commit'], host=direct['cpu'],
                          executable=direct['binary']['sha256'], face_host='', automatic=''))
        tabla(out/'hosts.csv', hosts)
        p0['W2-package'] = package, pkg+'runtime-edit/modified-results/', None
        for key,(z,folder,_) in p0.items():
            nml = folder.removesuffix('Results/')+'BESLE.nml'
            if key == 'W2-package':
                nml = pkg+'runtime-edit/BESLE-used.nml'
                method(z, pkg+'runtime-edit/', 'P0', key, methods, ordered=paired)
            else:
                prefix = folder.removesuffix('Results/')
                names = (['Transient.dat','Material_9.dat'] if key.startswith('W') else
                         ['Mesh/Box/Transient.dat','Material/Data/Isotropic/Material_9.dat'])
                input_files(z, prefix, 'P0', names, inputs)
                method(z, prefix, 'P0', key, methods, ordered=paired)
            normalized = re.sub(rb'mpi_processes\s*=\s*\d+', b'mpi_processes = N', normalizar(z.read(nml)))
            exigir(huella(normalized) == inputs['P0'], (key, 'P0 input'))
        if (data/'historico.zip').exists():
            past = stack.enter_context(ZipFile(data/'historico.zip'))
            exigir(past.read('runtime-edit/BESLE-used.nml') == package.read(pkg+'runtime-edit/BESLE-used.nml'),
                   'Historical input')
            history['historical'] = past,'runtime-edit/modified-results/',None
        for key in cases:
            rank = 4 if key == 'static_shear_supported' else 8
            fixed[key][f'L{rank}-standard'] = linux, f'reference/n{rank}/'+key+'/Results/', None
            fixed[key]['W8-package'] = package, pkg+'reference/n8/'+key+'/Results/', None
            if key == 'transient_17280':
                fixed[key].update(automatic)
            for label,(z,folder,_) in fixed[key].items():
                prefix = folder.removesuffix('Results/')
                nml = normalizar(z.read(prefix+'BESLE.nml'))
                exigir(huella(re.sub(rb'mpi_processes\s*=\s*\d+', b'mpi_processes = N',nml)) == inputs[key],
                       (key,label,'configuration'))
                if key == 'groups_50':
                    input_files(z, prefix, key, ['Groups/BCs_1.dat','Groups/BCs_2.dat'], inputs)
                if key == 'transient_17280':
                    method(z, prefix, key, label, methods, ordered=paired)
        tabla(out/'methods.csv', methods)
        (out/'input_hashes.json').write_text(json.dumps(inputs,indent=2)+'\n')
        all_pairs = []
        for key,sources in suites.items():
            all_pairs.extend(check_series(key, sources, 1440 if key.startswith('half') else 576, 1, out))
        for key,(points,steps) in cases.items():
            results = check_series(key, fixed[key], points, steps, out)
            if paired and key == 'transient_17280':
                original = [r for r in results if r['reference'] not in automatic and r['candidate'] not in automatic]
                exigir(len(original) == 28 and len(results) == 91, 'Incomplete cross-profile matrix')
                tabla(out/'transient_17280_original_pairs.csv', original)
            all_pairs.extend(results)
        all_pairs.extend(check_series('P0', {**history,**p0}, 1440, 200, out))
        all_pairs.extend(check_series('P3', general, 25920, 50, out))
        tabla(out/'matrix.csv',all_pairs)
        return all_pairs


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('data',type=Path)
    parser.add_argument('out',type=Path)
    parser.add_argument('--paired', action='store_true',
                        help='Require both bar profiles on each host and ordered mass in every transient.')
    args = parser.parse_args()
    pairs = run(args.data,args.out,paired=args.paired)
    raise SystemExit(int(any(not r['passed'] for r in pairs)))
