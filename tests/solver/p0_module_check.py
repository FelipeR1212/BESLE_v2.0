"""Reproduce the two archived P0 stress-module cross-overs without running a solver."""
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
from audit_e945c4c.lectura import exigir, fichero, huella, normalizar, salida, tabla
from check_reference_fields import p0_stiffness
from normal_series import pair
from p0_dispatch_check import log_check, package, sequence
from p0_installer_check import FILES, SETUPS, PRODUCTS, THREADS, STRESS, summarize
from p0_precision import geometry
from p0_runtime_check import ARCHIVES, check_packages, check_ranks, read_step
from profile_matrix import record

HERE = Path(__file__).resolve().parent
SOURCE = json.loads((HERE/'p0-module-source.json').read_text())
MODULE = 'Response_S_S.f90'
BUILDS = ('original-fast', 'original-strict', 'current')
LABELS = ('shipped-past', 'original-fast', 'original-strict',
          'current-inverse', 'current-balanced', 'shipped-now')
TERMS = ('archive_host', 'past_bridge', 'local_compiler', 'local_source',
         'local_method', 'current_bridge', 'candidate_host')


def checksum_list(raw):
    files = {}
    for line in raw.decode('ascii').splitlines():
        m = re.fullmatch(r'([0-9a-f]{64}) [ *](.+)', line)
        exigir(m and m[2] not in files, 'Bad or duplicate checksum')
        files[m[2]] = m[1]
    exigir(bool(files), 'Empty inventory')
    return files


def check_flags(command, fast, contract):
    flags = command.split()
    options = [x for x in flags if x in ('-ffast-math', '-fno-fast-math')]
    optim = [x for x in flags if x.startswith('-O')]
    fp = [x for x in flags if x.startswith('-ffp-contract=')]
    exigir(optim[-1:] == ['-O3'] and options[-1:] == ['-ffast-math' if fast else '-fno-fast-math']
           and fp == (['-ffp-contract=off'] if contract else []), 'Unexpected arithmetic flags')
    return 'fast' if fast else 'strict'


def check_objects(objects):
    ref = objects[BUILDS[0]]
    for variant in BUILDS[1:]:
        run = objects[variant]
        exigir(set(ref) == set(run), 'Object list changed')
        delta = sorted(k for k in ref if run[k] != ref[k])
        exigir(delta == [MODULE], 'Changed objects: ' + repr(delta))
    exigir(len({objects[k][MODULE] for k in BUILDS}) == 3, 'Indistinguishable local objects')


def build_info(z, group):
    origin = SOURCE[group]
    exigir(origin['commit'] == SETUPS[group][0], 'Upstream revision')
    count = 21 if group == 'past' else 22
    objects, flags, commands = {}, {}, {}
    binaries = checksum_list(z.read('binaries.sha256'))
    for build in BUILDS:
        name = 'now' if build == 'current' else 'past'
        local = z.read(build+'.f90')
        exigir(huella(normalizar(local)) == SOURCE[name]['local'], 'Local module source')
        sums = checksum_list(z.read(build+'.sources'))
        exigir(sums.pop(MODULE) == huella(local) and huella(json.dumps(sums, sort_keys=True).encode())
               in (origin['lf'], origin['crlf']), 'Other source files changed')
        cmake = normalizar(z.read(build+'.cmake'))
        extra = None
        if group == 'past' and build != 'original-fast':
            extra = '-fno-fast-math -ffp-contract=off'
        if group == 'now' and build == 'original-fast':
            extra = '-ffast-math'
        if extra:
            suffix = ('\nset_property(SOURCE BESLE_ROOT/src/'+MODULE+
                      ' APPEND PROPERTY COMPILE_OPTIONS '+extra+')\n').encode()
            exigir(cmake.endswith(suffix), 'Unexpected source override')
            cmake = cmake[:-len(suffix)]
        exigir(huella(cmake) == origin['cmake'], 'Build recipe changed')
        obj = checksum_list(z.read(build+'.objects'))
        cmd = {}
        for entry in record(z, build+'.json'):
            file = PureWindowsPath(entry['file']).name
            exigir(file not in cmd and PureWindowsPath(entry['output']).name == file+'.obj', 'Compile output')
            cmd[file] = entry['command']
            fast = (build == 'original-fast' if file == MODULE else
                    group == 'past' and file not in ('Model_inputs.f90','Set_parameters.f90'))
            result = check_flags(cmd[file], fast, group == 'now' or (file == MODULE and not fast))
            if file == MODULE:
                flags[build] = result
        exigir(len(cmd) == count and {f+'.obj' for f in cmd} == set(obj), 'Missing translation unit')
        commands[build] = {k:v for k,v in cmd.items() if k != MODULE}
        objects[build] = {k:obj[k+'.obj'] for k in cmd}
    exigir(all(c == commands[BUILDS[0]] for c in commands.values()), 'Other compile commands changed')
    check_objects(objects)
    return dict(commit=origin['commit'], unchanged_objects=count-1, flags=flags,
                local_objects={b:objects[b][MODULE] for b in BUILDS},
                executables={b:binaries['modules-trial/'+b+'.exe'] for b in BUILDS})


def read_job(z, group, lab, inventory, series):
    data = record(z, 'report.json')
    exigir(data['group'] == group and set(data['cases']) == set(LABELS), 'Unexpected case list')
    host = check_packages(data, inventory, lab)
    builds = build_info(z, group)
    modules = dict(inventory['now'])
    modules.pop('besle.exe')
    modules['msmpi.dll'] = host['msmpi']['sha256']
    baseline = data['cases']['shipped-now']
    kernel = baseline['kernel']
    runs = {}
    for label in LABELS:
        case = data['cases'][label]
        local = 'past' if label in LABELS[:3] else 'now'
        solver = label.split('-')[1] if label.startswith('shipped-') else group
        method = 'inverse' if local == 'past' else 'legacy' if label == 'current-inverse' else 'balanced'
        binary = (SETUPS[solver][2] if label.startswith('shipped-') else
                  builds['executables']['current' if label.startswith('current-') else label])
        exigir((case['host'], case['local'], case['method'], case['binary']) ==
               (solver, local, method, binary) and case['loaded'] == baseline['loaded'], 'Wrong variant')
        trace = record(z, label+'/runtime.json')
        check_ranks(trace, modules, case['loaded'], label)
        settings = dict.fromkeys(THREADS, '1')
        settings['MSMPI_PROGRESS_SPIN_LIMIT'] = '16'
        if method == 'legacy':
            settings['BESLE_STRESS_RECOVERY'] = 'legacy'
        exigir(trace['binary']['sha256'] == binary and trace['settings'] == settings, 'Runtime controls')
        for path, expected in FILES.items():
            exigir(huella(z.read(label+'/'+path)) == expected, 'Unmatched input '+path)
        log = z.read(label+'/BESLE.log').decode('utf8', errors='replace')
        log_check(log, label)
        exigir(case['kernel'] == kernel and re.findall(r'\bCore:\s*([\w-]+)', log) == [kernel]*2, 'Dispatch')
        if local == 'now':
            text = 'legacy inverse' if method == 'legacy' else 'balanced DGESV'
            exigir('Stress recovery: ' + text in log, 'Stress path')
        else:
            exigir('Stress recovery:' not in log, 'Unexpected recovery control')
        exigir(log.count('DRM mass ordered solve, n=432 region=') == (10 if solver == 'now' else 0),
               'Regional mass path')
        series[group+'/'+label] = sequence(z, label+'/Results/', case['hashes'])
        runs[label] = dict(sha256=binary, solver=solver, module=local, method=method, seconds=trace['seconds'])
    return dict(host=host, builds=builds, kernel=kernel, observed_modules=baseline['loaded'], runs=runs)


def collect(stack, data):
    pins = json.loads((HERE/'p0-module-data.json').read_text())
    past = json.loads((HERE/'desktop-artifacts.json').read_text())
    lab = pins['revision']
    spec = pins['jobs'].copy()
    exigir(set(spec) == set(PRODUCTS), 'Incomplete jobs')
    spec.update({name:past[name] for name in ARCHIVES.values()})
    series, inventory, meta = {}, {}, {}

    def source(label):
        item = spec[label]
        path = data/item['name']
        exigir(fichero(path) == item['sha256'], 'Wrong archive '+label)
        z = stack.enter_context(ZipFile(path))
        exigir(len(z.namelist()) == len(set(z.namelist())), 'Duplicate ZIP path')
        return z

    for group, label in ARCHIVES.items():
        z = source(label)
        h, series[label], config = package(z, group == 'past')
        setup = huella(z.read('dist/BESLE-2.1.1-Windows-x64-Setup.exe'))
        exigir((h['commit'],setup,h['modules']['besle.exe']) == SETUPS[group] and
               huella(config) == FILES['BESLE.nml'], 'Wrong installer case')
        inventory[group] = {k:v for k,v in h['modules'].items() if k == 'besle.exe' or k.endswith('.dll')}
    for group in PRODUCTS:
        meta[group] = read_job(source(group), group, lab, inventory, series)
    return series, dict(lab=lab, jobs=meta, inputs=spec)


def path_names(group):
    return ['archive', *(group+'/'+name for name in LABELS), 'candidate']


def contrasts():
    yield 'archive', 'candidate'
    for group in PRODUCTS:
        for a,b in combinations(path_names(group),2):
            if (a,b) != ('archive','candidate'):
                yield a,b
    for key in LABELS:
        yield 'past/'+key, 'now/'+key


def signed_terms(values):
    """Exact telescoping decomposition of one path in the stored binary64 values."""
    exigir(len(values) == len(TERMS)+1, 'Incomplete path')
    x = [Fraction(float(a)) for a in values]
    delta = dict(zip(TERMS, (r-l for l,r in zip(x,x[1:]))))
    exigir(sum(delta.values()) == x[-1]-x[0], 'Signed difference mismatch')
    return delta


def material_change(reference, candidate, eps_old, eps_now, factor, tolerance):
    """Both signed terms use the radius of the archived stress entry."""
    x, y, u, v, e, r = [Fraction(float(z)) for z in
                         (reference, candidate, eps_old, eps_now, factor, tolerance)]
    exigir(e > 0 and r > 0 and abs(y-x) > r, 'Need an out-of-tolerance stress')
    strain = e*(v-u)
    residual = (y-e*v) - (x-e*u)
    exigir(strain + residual == y-x, 'Constitutive decomposition')
    high = (abs(strain) > r, abs(residual) > r)
    label = {(False,False):'combined', (True,False):'strain', (False,True):'residual',
             (True,True):'both'}[high]
    return dict(strain_term_MPa=float(strain), residual_term_MPa=float(residual),
                old_residual_MPa=float(x-e*u), new_residual_MPa=float(y-e*v),
                old_over=abs(x-e*u)>r, new_over=abs(y-e*v)>r, category=label,
                same_sign=strain*residual > 0)


def tolerance(stress):
    return TOLERANCE['atol'] + TOLERANCE['rtol'] * abs(stress)


def evaluate_sites(step, fields, ids, sites, factor):
    a,b = (fields[k]['Sigma_ij'] for k in ('archive','candidate'))
    radii = tolerance(a)
    bad = np.argwhere(abs(b-a) > radii)
    for i, j in bad:
        material = material_change(a[i,j], b[i,j], fields['archive']['Epsilon_ij'][i,j],
                                   fields['candidate']['Epsilon_ij'][i,j], factor, radii[i,j])
        for group in PRODUCTS:
            values = [fields[label]['Sigma_ij'][i,j] for label in path_names(group)]
            terms = signed_terms(values)
            threshold = Fraction(float(radii[i,j]))
            row = dict(solver=group, step=step, row=int(i)+1, region=int(i)//144+1, vertex=int(ids[i])+1,
                       tensor=STRESS[j], radius_MPa=radii[i,j], archive_MPa=a[i,j], candidate_MPa=b[i,j],
                       **material)
            change = sum(terms.values())
            row['method_same_sign'] = terms['local_method']*change > 0
            row['method_relative_gap'] = float(abs(terms['local_method']/change - 1))
            for key, value in terms.items():
                row[key+'_MPa'] = float(value)
                row[key+'_over'] = abs(value) > threshold
            for name, value in zip(LABELS, values[1:-1]):
                row[name+'_MPa'] = value
                row[name+'_over'] = bool(abs(value-a[i,j]) > radii[i,j])
            sites.append(row)
    return len(bad)


def constitutive(fields, stiffness):
    stress, strain = fields['Sigma_ij'], fields['Epsilon_ij']
    implied = strain @ stiffness.T
    delta = abs(stress-implied)
    i,j = np.unravel_index(delta.argmax(), delta.shape)
    return dict(max_MPa=float(delta[i,j]), row=int(i)+1, component=STRESS[j], stress_MPa=stress[i,j],
                implied_MPa=implied[i,j], over=int(np.sum(delta > tolerance(stress))), count=delta.size)


def compare_pair(a, b, step):
    out = []
    pair(out, '', step, a,b)
    item = out[0]
    for field in ('POINTS','Disp','Sigma_ij','Epsilon_ij','sigma_VM'):
        item[field+'_changed'] = int(np.count_nonzero(a[field] != b[field]))
    x, y = a['Sigma_ij'], b['Sigma_ij']
    failed = [(step, int(i)+1, STRESS[j]) for i,j in np.argwhere(abs(y-x) > tolerance(x))]
    exigir(len(failed) == item['Sigma_ij_excess'], 'Stress failure count')
    return item, failed


def overlap(left, right):
    return dict(shared=len(left & right), missing=len(left - right), extra=len(right - left))


def run(data, output):
    xyz, vertices, _ = geometry()
    stiffness = p0_stiffness()
    pairs = list(contrasts())
    exigir(len(pairs) == len(set(pairs)) == 61, 'Incomplete contrasts')
    rows, sites, laws = [], [], []
    failed = {a+' vs '+b:set() for a,b in pairs}
    with ExitStack() as stack:
        series, origins = collect(stack, data)
        exigir(set(series) == {key for p in pairs for key in p}, 'Series coverage')
        for step in range(1,201):
            fields, hashes = read_step(series, step)
            count = evaluate_sites(step, fields, vertices, sites, stiffness[0,0])
            cache = {}
            for key, x in fields.items():
                exigir(np.max(abs(x['POINTS']-x['Disp']-xyz)) < 1.e-15, 'Unexpected mesh')
                laws.append(dict(series=key, step=step, **constitutive(x, stiffness)))
            for left,right in pairs:
                token = (hashes[left], hashes[right])
                if token not in cache:
                    cache[token] = compare_pair(fields[left], fields[right], step)
                r, positions = cache[token]
                item = dict(r, pair=left+' vs '+right, identical=token[0] == token[1])
                failed[item['pair']].update(positions)
                if (left,right) == ('archive','candidate'):
                    exigir(count == item['excess'], 'Unexpected non-stress failure')
                rows.append(item)
    summary = summarize(rows)
    reference = failed['archive vs candidate']
    for name, result in summary.items():
        sample = [v for v in rows if v['pair'] == name]
        for key in sample[0]:
            if key.endswith('_changed'):
                result[key] = sum(r[key] for r in sample)
        result.update(overlap(reference,failed[name]))
    totals = {}
    for name in series:
        part = [r for r in laws if r['series'] == name]
        totals[name] = dict(count=sum(r['count'] for r in part), over=sum(r['over'] for r in part),
                            worst=max(part, key=lambda r:r['max_MPa']))
    budget = {}
    for group in PRODUCTS:
        part = [r for r in sites if r['solver'] == group]
        exigir(len(part) == len(reference), 'Site count')
        budget[group] = {k:sum(r[k] for r in part) for k in part[0] if k.endswith('_over')}
        budget[group].update(method_same_sign=sum(r['method_same_sign'] for r in part),
                             max_method_relative_gap=max(r['method_relative_gap'] for r in part))
    output.mkdir(parents=True,exist_ok=False)
    tabla(output/'steps.csv',rows)
    tabla(output/'sites.csv',sites)
    tabla(output/'constitutive.csv',laws)
    salida(output/'origins.json',origins)
    salida(output/'constitutive.json',totals)
    salida(output/'budget.json',budget)
    salida(output/'positions.json',{k:sorted(v) for k,v in failed.items()})
    salida(output/'summary.json',summary)
    for group in PRODUCTS:
        labels = path_names(group)
        for left,right in zip(labels,labels[1:]):
            result = summary[left+' vs '+right]
            print(left, 'vs',right,result['passed'],'passed,',result['identical'],'identical,',
                  result['Disp_changed'],'changed displacement entries,',result['excess'],'violations,',
                  result['shared'],'shared')
    return int(any(r['passed'] != 200 or r['global_L2'] > TOLERANCE['max_relative_l2']
                   for r in summary.values()))


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('data', type=Path)
    parser.add_argument('output', type=Path)
    raise SystemExit(run(**vars(parser.parse_args())))
