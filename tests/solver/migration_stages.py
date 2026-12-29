"""Separate strict migration errors on the first step, offline.

Run from the repository root with Python 3.12, SciPy, NumPy and threadpoolctl:
  python3 tests/solver/migration_stages.py data output
Use the two migration-native.json artifacts and both solver ZIPs listed below.
Workers need an x86 host with AVX512_SKX and selectable OpenBLAS kernels.

Only the stock VTK pair in each case measures the actual migration. Other
pairs are controls. The crossed local systems need not be realizable meshes.
Their reference is the exact solution of each system projected in MPa.
Use the original VTK radius in fields/native/terms and a common radius
from the rounded exact stress in cross/controls. Entries above one are
diagnostic flags. VTK comparisons use the unmodified official comparator.
A replay kernel must recover all recorded solution bytes on the corresponding
inputs. This does not establish equivalence on other inputs or hardware.
"""
from argparse import ArgumentParser
from contextlib import ExitStack
from fractions import Fraction
from itertools import product
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np

from acceptance import compare, TOLERANCE
from audit_e945c4c.lectura import exigir, fichero, huella, salida, tabla
from migration_factors import check_pair, solve_one
from migration_native import (BEFORE, CASES, HERE, MODES, PLATFORMS, TRACED, VTK,
                              builds, geometry, read_run, record, split)
from p0_dispatch_check import COMPONENTS, vertex_rows
from p0_input_box import read_block
from p0_inverse_check import as_q
from p0_kernel_pairs import opened, threshold
from p0_kernel_stages import check_cpu, project
from p0_roundoff import exact_solution, triangular

# Unmodified endpoints from the solver workflow, run 52459958812.
SOLVER = {
    'linux': dict(name='18119607588-solver-linux.zip',
                  sha256='b4663f0c93c068a194551ac6b28620563e7034292eca4f6cea639a32e20afdc1'),
    'windows': dict(name='18120215095-solver-windows.zip',
                    sha256='94189036bef3fd67073bfeea8cf14e27a2e0870c3802ae2959e3e4641e7bbdf6'),
}
GROUPS = ('strict', 'current-ordered')
METHOD = {m: m if m != 'balanced' else 'scaled-direct' for m in TRACED}
LOCAL = {'Sandybridge': 'Sandybridge', 'Cooperlake': 'SkylakeX'}
KERNELS = tuple(LOCAL.values())
LEVELS = (50, 100)
SOURCES = ('half', 'auto-blas')
TERMS = ('undo_export', 'undo_product', 'undo_inversion', 'undo_lu',
         'equations', 'scaled_solve', 'export')


def identical(x, y):
    return x.shape == y.shape and x.dtype == y.dtype and x.tobytes() == y.tobytes()


def load_group(z, system, case, group, reported, binaries, xyz):
    data, traces, kernels, libs = {}, {}, set(), set()
    for mode in MODES:
        key = '/'.join((case, group, mode))
        data[mode], raw, kernel, lib = read_run(z, system, key, reported[key], binaries, xyz)
        kernels.add(kernel)
        libs.add(lib)
        if raw is not None:
            traces[mode] = raw
    exigir(set(traces) == set(TRACED) and len(kernels) == len(libs) == 1, 'Trial inventory')
    kernel = kernels.pop()
    exigir(kernel == ('Cooperlake' if case == 'auto-blas' else 'Sandybridge'), 'Native dispatch')
    raw = split(traces['inverse'])[0]
    exigir(all(split(t)[0] == raw for t in traces.values()), 'Equations changed under observation')
    exigir(data['legacy'][1] == data['inverse'][1] and
           data['stock'][1] == data['inverse' if group == 'strict' else 'balanced'][1],
           'Observer changed stock output')
    blocks = {m: read_block(t, 'standard') for m, t in traces.items()}
    w, a, b = blocks['inverse'][:3]
    return dict(w=w, a=a, b=b, x={m: t[-1] for m, t in blocks.items()}, fields=data,
                kernel=kernel, blas=libs.pop(), equations=huella(raw))


def compare_vtks(temp, native, stock, system, case, pair):
    old, new = (item['fields'] for item in pair)
    saved = record(stock, f'baseline-strict/{case}/migration.json')
    exigir(all(saved['tolerance'][k] == v for k, v in TOLERANCE.items()), 'Different limits')
    target = stock.read(f'{case}/Results/{VTK}')
    origin = stock.read(f'baseline-strict/{case}/Results/{VTK}')
    exigir(huella(target) == new['stock'][1] and huella(origin) == old['stock'][1],
           'Stock files differ across workflow runs')
    left, right = temp/'original', temp/'current'
    left.mkdir(exist_ok=True)
    right.mkdir(exist_ok=True)
    (right/VTK).write_bytes(target)
    rows = []
    for mode in ('stock', *TRACED):
        raw = origin if mode == 'stock' else native.read(f'{case}/strict/{mode}/Results/{VTK}')
        exigir(huella(raw) == old[mode][1], 'Different variant')
        (left/VTK).write_bytes(raw)
        replay = compare(left, right, 1)
        c = check_pair(old[mode][0], new['stock'][0], replay)
        exigir(c['total'] == 29775, 'Incomplete VTK comparison')
        if mode == 'stock':
            exigir(all(saved[k] == v for k, v in replay.items()), 'Archived comparison drift')
        rows.append(dict(system=system, case=case, profile=mode, original_sha256=huella(raw),
                         current_sha256=huella(target), **replay))
    return rows


def prepare(data, temp, out):
    spec = json.loads((HERE/'migration-native.json').read_bytes())
    xyz, ids, groups = geometry()
    cases, comparisons, metadata, sites = {}, [], [], set()
    with ExitStack() as stack:
        for system in PLATFORMS:
            pin = spec['artifacts'][system]
            native = opened(stack, data, pin)
            stock = opened(stack, data, SOLVER[system])
            host, reported = record(native, 'host.json'), record(native, 'report.json')
            exigir(host['commit'] == pin['commit'] and host['old_commit'] == BEFORE
                   and host['system'].lower().startswith(system), 'Wrong native build')
            binaries, checks = builds(native, system)
            libs = set()
            for case in CASES:
                pair = tuple(load_group(native, system, case, g, reported, binaries, xyz) for g in GROUPS)
                cases[system, case] = pair
                vtks = compare_vtks(temp, native, stock, system, case, pair)
                comparisons.extend(vtks)
                vertices = vertex_rows(*(p['fields']['stock'][0] for p in pair), ids, xyz)
                exigir(sum(len(v['rows']) for v in vertices) == vtks[0]['violations'],
                       'Unaccounted violations')
                for v in vertices:
                    key = v['vertex_id']-1, v['component']-1
                    exigir(v['field'] == 'Sigma_ij' and v['rows'] == list(groups[key[0]]+1),
                           'Unexpected location or partial vertex')
                    sites.add(key)
                for group, p in zip(GROUPS, pair, strict=True):
                    libs.add(p['blas'])
                    np.savez(temp/f'{system}-{case}-{group}.npz', a=p['a'], b=p['b'])
                    metadata.append(dict(system=system, case=case, group=group,
                                         kernel=p['kernel'], blas=p['blas'], equations=p['equations'],
                                         build=checks['strict' if group == 'strict' else 'current']))
            exigir(len(libs) == 1, 'Library changed within host')
    exigir(sites, 'Expected archived stress discrepancies')
    tabla(out/'vtk.csv', comparisons)
    salida(out/'inputs.json', dict(stock=SOLVER, native=spec['artifacts'], inputs=metadata))
    return cases, sorted(sites), comparisons


def runtime(requested):
    import scipy.linalg
    from threadpoolctl import threadpool_info
    libs = [dict(kernel=r.get('architecture'), threads=r['num_threads'], api=r['internal_api'],
                 version=r['version'], sha256=fichero(Path(r['filepath'])))
            for r in threadpool_info() if r['user_api'] == 'blas']
    exigir(libs and all(r['api'] == 'openblas' and r['kernel'] == requested and
                       r['threads'] == 1 for r in libs), 'Unexpected local dispatch')
    return dict(scipy=scipy.__version__, numpy=np.__version__, system=platform.system(),
                python=platform.python_version(), machine=platform.machine(), libraries=libs)


def solve_controls(temp, tag, system, a, kernel):
    for rhs in SOURCES:
        with np.load(temp/f'{system}-{rhs}-strict.npz', allow_pickle=False) as inputs:
            b = inputs['b']
        controls = {}
        for mode in TRACED:
            solutions = [np.stack([solve_one(mat, load*scale, METHOD[mode])[0]
                                   for mat, load in zip(a, b, strict=True)]) for scale in (1, 2)]
            exigir(identical(2*solutions[0], solutions[1]), 'Nonlinear scaling of local solution')
            controls[mode] = solutions[0]
        np.savez(temp/f'{tag}-{kernel}-{rhs}.npz', **controls)


def worker(temp, phase, kernel):
    check_cpu()
    from scipy.linalg.lapack import dgetrf, dgetri
    info = runtime(kernel)
    for system, case, group in product(PLATFORMS, CASES, GROUPS):
        tag = f'{system}-{case}-{group}'
        if phase == 'factor':
            with np.load(temp/(tag+'.npz'), allow_pickle=False) as inputs:
                a, b = inputs['a'], inputs['b']
            factors, pivots, solutions = [], [], {m: [] for m in TRACED}
            for mat, rhs in zip(a, b, strict=True):
                f, p, status = dgetrf(mat.copy(order='F'))
                exigir(status == 0 and np.isfinite(f).all(), 'DGETRF failed')
                factors.append(f)
                pivots.append(p)
                for mode in TRACED:
                    solutions[mode].append(solve_one(mat, rhs, METHOD[mode])[0])
            np.savez(temp/f'{tag}-{kernel}.npz', lu=factors, piv=pivots, **solutions)
            if group == 'strict':
                solve_controls(temp, tag, system, a, kernel)
        elif group == 'strict':
            for source in KERNELS:
                inverses = []
                with np.load(temp/f'{tag}-{source}.npz', allow_pickle=False) as inputs:
                    for f, p in zip(inputs['lu'], inputs['piv'], strict=True):
                        v, status = dgetri(f.copy(order='F'), p.copy(), lwork=15)
                        exigir(status == 0 and np.isfinite(v).all(), 'DGETRI failed')
                        inverses.append(v)
                np.save(temp/f'{tag}-{source}-{kernel}.npy', np.stack(inverses), allow_pickle=False)
    exigir(info == runtime(kernel), 'Changed local environment')
    salida(temp/f'{phase}-{kernel}.json', info)


def run_workers(temp, cases, out):
    check_cpu()
    versions = {}
    for phase, kernel in product(('factor', 'inverse'), KERNELS):
        env = dict(os.environ, OPENBLAS_CORETYPE=kernel, OPENBLAS_NUM_THREADS='1',
                   OMP_NUM_THREADS='1', MKL_NUM_THREADS='1', GOTO_NUM_THREADS='1')
        subprocess.run([sys.executable, __file__, str(temp), phase, '--kernel', kernel], env=env, check=True)
        versions[phase, kernel] = json.loads((temp/f'{phase}-{kernel}.json').read_bytes())
    exigir(all(versions['factor', k] == versions['inverse', k] for k in KERNELS), 'Environment drift')
    salida(out/'workers.json', {k: versions['factor', k] for k in KERNELS})
    checks = []
    for (system, case), pair in cases.items():
        for group, p in zip(GROUPS, pair, strict=True):
            k = LOCAL[p['kernel']]
            with np.load(temp/f'{system}-{case}-{group}-{k}.npz', allow_pickle=False) as batch:
                for mode, x in p['x'].items():
                    exigir(identical(x, batch[mode]), (system, case, group, mode, 'Native X mismatch'))
                    checks.append(dict(system=system, case=case, group=group, mode=mode,
                                       recorded=p['kernel'], local=k, values=x.size,
                                       sha256=huella(x.tobytes())))
    tabla(out/'replay.csv', checks)
    return checks


def multiply(inverses, loads):
    """Fixed product order, including the zero terms, matching the historical method."""
    exigir(inverses.shape == (len(loads), 15, 15) and loads.shape[1:] == (15, 3), 'Product shapes')
    x = np.zeros_like(loads)
    for k in range(15):
        x += inverses[:, :, k, None] * loads[:, None, k, :]
    exigir(np.isfinite(x).all(), 'Nonfinite product')
    return x


def exact_projection(w, a, b, groups):
    """Solve each system twice in rational arithmetic, then project before rounding."""
    weights = as_q(w)
    solutions = np.stack([exact_solution(mat, rhs) for mat, rhs in zip(a, b, strict=True)])
    local = (weights @ solutions.transpose(0, 2, 1)).reshape(-1, 6)
    exigir(np.array_equal(np.sort(np.concatenate(groups)), np.arange(len(local))),
           'Invalid regional partition')
    projected = np.full(local.shape, None, dtype=object)
    for rows in groups:
        projected[rows] = local[rows].sum(axis=0)/(len(rows)*1_000_000)
    exigir(all(isinstance(x, Fraction) for x in projected.flat), 'Uncovered regional node')
    return projected


def signed_terms(values):
    """Telescope from old file to new file with one fixed original radius."""
    exigir(len(values) == len(TERMS)+1, 'Stage sequence')
    q = [Fraction(v) for v in values]
    radius = Fraction(threshold(float(q[0])))
    total = (q[-1]-q[0])/radius
    parts = [(r-l)/radius for l, r in zip(q[:-1], q[1:], strict=True)]
    exigir(sum(parts) == total, 'Stage closure')
    return dict(observed=float(total), **dict(zip(TERMS, map(float, parts), strict=True)))


def attribution(rows, c, old, new, exact_old, exact_new, lu, piv, inverses):
    """Use rational sums at each vertex. Never round individual element increments."""
    i = rows[0]
    start, stop = (p['fields']['stock'][0]['Sigma_ij'][i, c] for p in (old, new))
    weights = as_q(old['w'])
    sums = [Fraction(0) for _ in range(4)]
    for j in rows:
        e, k = divmod(j, 3)
        b = old['b'][e]
        states = [as_q(old['x']['inverse'][e, :6]), as_q(inverses[e, :6]) @ as_q(b),
                  triangular(lu[e], piv[e], b)[:6], as_q(new['x']['balanced'][e, :6])]
        for h, x in enumerate(states):
            sums[h] += (weights[k] @ x[c]) / (len(rows)*1_000_000)
    return signed_terms([start, *sums[:3], exact_old[i, c], exact_new[i, c], sums[3], stop])


def profile(delta, radius, ids):
    exigir(delta.shape == radius.shape == (len(ids), 6) and np.isfinite(delta).all()
           and np.isfinite(radius).all() and (radius > 0).all(), 'Invalid projected difference')
    ratios = abs(delta)/radius
    r, c = np.unravel_index(ratios.argmax(), ratios.shape)
    rows, columns = np.nonzero(abs(delta) > radius)
    return dict(excess=int(len(rows)), sites=len(set(zip(ids[rows], columns))),
                peak=float(ratios[r, c]), peak_vertex=int(ids[r])+1, peak_tensor=COMPONENTS[c],
                max_MPa=float(abs(delta).max()))


def native_stages(temp, system, case, pair, exact, sites, ids, groups, tables):
    old, new = pair
    exigir(identical(old['w'], new['w']), 'Different vertex weights')
    kernel = LOCAL[old['kernel']]
    prefix = f'{system}-{case}-strict-{kernel}'
    inv = np.load(temp/f'{prefix}-{kernel}.npy', allow_pickle=False)
    exigir(identical(multiply(inv, old['b']), old['x']['inverse']), 'Inverse application')
    with np.load(temp/f'{prefix}.npz', allow_pickle=False) as batch:
        lu, piv = batch['lu'], batch['piv']
    label = dict(system=system, case=case)
    for vertex, c in sites:
        rows = groups[vertex]
        terms = attribution(rows, c, old, new, *exact, lu, piv, inv)
        tables['terms'].append(dict(**label, vertex=vertex+1, region=int(rows[0])//144+1,
                                    tensor=COMPONENTS[c], rows=' '.join(map(str, rows+1)), **terms))
    original, current = (p['fields']['stock'][0]['Sigma_ij'] for p in pair)
    radius = threshold(original)
    observed = abs(current-original) > radius
    # Subtract as fractions first. Otherwise small export errors can round to zero.
    stages = [as_q(original), exact[0], exact[1], as_q(current)]
    previous = None
    for name, l, r in zip(('old_to_exact', 'equations', 'exact_to_new'), stages[:-1], stages[1:], strict=True):
        d = r-l
        previous = d if previous is None else previous+d
        tables['fields'].append(dict(**label, stage=name, **profile(d.astype(float), radius, ids)))
    exigir(np.array_equal(previous, stages[-1]-stages[0]), 'Full field closure')
    historical = abs(exact[0]-stages[0]) > as_q(radius)
    tables['locations'].append(dict(**label, observed=int(observed.sum()),
                                    old_exact=int(historical.sum()),
                                    shared=int((historical & observed).sum()),
                                    old_only=int((historical & ~observed).sum()),
                                    migration_only=int((observed & ~historical).sum())))
    for group, p, truth in zip(GROUPS, pair, exact, strict=True):
        for mode, x in p['x'].items():
            projected = project(groups, p['w'], x)
            vtk_values = p['fields'][mode][0]['Sigma_ij']
            delta = abs(projected-vtk_values)
            exigir(delta.max() < 1.e-11, 'Inconsistent trace projection')
            tables['native'].append(dict(**label, group=group, method=mode,
                                    projection_MPa=float(delta.max()),
                                    **profile((as_q(vtk_values)-truth).astype(float), radius, ids)))


def half_inputs(source):
    """Normalize the two measured load families once before crossing them with A."""
    full, half, auto = (source[k]['b'] for k in ('legacy', 'half', 'auto-blas'))
    exigir(identical(full, 2*half) and not identical(auto, half), 'Recorded RHS relation')
    return {'half': half, 'auto-blas': auto}


def projected_scores(groups, w, x, truth, ids):
    half = project(groups, w, x)
    exigir(identical(2*half, project(groups, w, 2*x)), 'Projection scaling')
    delta = (truth-as_q(half)).astype(float)
    reference = truth.astype(float)
    for level in LEVELS:
        scale = level//50
        yield level, profile(scale*delta, threshold(scale*reference), ids)


def crossed(temp, system, source, exact, ids, groups, tables):
    loads = half_inputs(source)
    w = source['half']['w']
    for case, p in source.items():
        exigir(identical(w, p['w']), 'Crossed interpolation')
        tag = f'{system}-{case}-strict'
        factors = []
        for k in KERNELS:
            with np.load(temp/f'{tag}-{k}.npz', allow_pickle=False) as data:
                factors.append((data['lu'], data['piv']))
        tables['factor'].append(dict(system=system, matrix=case,
            different_lu=int(np.count_nonzero(factors[0][0] != factors[1][0])),
            different_pivots=int(np.count_nonzero(factors[0][1] != factors[1][1]))))
        for rhs, b in loads.items():
            # When A and B come from the same run, reuse its verified exact solution.
            if case == 'legacy' and rhs == 'half':
                truth = exact[case]/2
            elif case == rhs:
                truth = exact[case]
            else:
                truth = exact_projection(w, p['a'], b, groups)
            for factor in KERNELS:
                with np.load(temp/f'{tag}-{factor}-{rhs}.npz', allow_pickle=False) as controls:
                    for mode in TRACED:
                        x = controls[mode]
                        if mode == 'inverse':
                            v = np.load(temp/f'{tag}-{factor}-{factor}.npy', allow_pickle=False)
                            exigir(identical(x, multiply(v, b)), 'Crossed inverse mismatch')
                            continue
                        for level, score in projected_scores(groups, w, x, truth, ids):
                            tables['controls'].append(dict(system=system, matrix=case, rhs=rhs,
                                MPa=level, kernel=factor, method=mode, **score))
            for factor, inverse in product(KERNELS, repeat=2):
                inv = np.load(temp/f'{tag}-{factor}-{inverse}.npy', allow_pickle=False)
                x = multiply(inv, b)
                exigir(identical(2*x, multiply(inv, 2*b)), 'Power-of-two scaling')
                for level, score in projected_scores(groups, w, x, truth, ids):
                    scale = level//50
                    observed = (rhs == ('half' if case == 'legacy' else case)
                                and level == (100 if case == 'legacy' else 50)
                                and factor == inverse == LOCAL[p['kernel']])
                    if observed:
                        exigir(identical(scale*x, p['x']['inverse']), 'Native corner')
                    tables['cross'].append(dict(system=system, matrix=case, rhs=rhs, MPa=level,
                        factor=factor, inversion=inverse, native_corner=observed, **score))


def analyze(temp, cases, sites, out):
    _, ids, groups = geometry()
    tables = {k: [] for k in ('fields', 'native', 'terms', 'cross', 'factor', 'controls', 'locations')}
    for system in PLATFORMS:
        source, exact = {}, {}
        for case in CASES:
            print(system, case, flush=True)
            pair = cases[system, case]
            truth = [exact_projection(p['w'], p['a'], p['b'], groups) for p in pair]
            native_stages(temp, system, case, pair, truth, sites, ids, groups, tables)
            source[case], exact[case] = pair[0], truth[0]
        crossed(temp, system, source, exact, ids, groups, tables)
    for key, rows in tables.items():
        tabla(out/(key+'.csv'), rows)
    return tables


def matched_design(tables):
    """Compare four methods on exactly the same designs, excluding mixed-kernel inverses."""
    expected = set(product(PLATFORMS, CASES, SOURCES, LEVELS, KERNELS))
    measurements = {k: {} for k in TRACED}
    for r in tables['cross'] + tables['controls']:
        if 'inversion' in r and r['factor'] != r['inversion']:
            continue
        key = (r['system'], r['matrix'], r['rhs'], r['MPa'], r.get('kernel', r.get('factor')))
        rows = measurements[r.get('method', 'inverse')]
        exigir(key in expected and key not in rows, 'Unknown or duplicate design')
        rows[key] = r
    exigir(all(set(rows) == expected for rows in measurements.values()), 'Incomplete controls')
    return {mode: dict(trials=len(rows), flagged=sum(r['excess'] > 0 for r in rows.values()),
                       peak=max(r['peak'] for r in rows.values())) for mode, rows in measurements.items()}


def run(data, out):
    check_cpu()
    out.mkdir(parents=True, exist_ok=False)
    with TemporaryDirectory() as scratch:
        temp = Path(scratch)
        cases, sites, comparisons = prepare(data, temp, out)
        checks = run_workers(temp, cases, out)
        tables = analyze(temp, cases, sites, out)
    native = [r for r in tables['cross'] if r['native_corner']]
    exigir(len(native) == len(cases) and len(tables['cross']) == len(cases)*16, 'Crossed inventory')
    counts = {}
    for mode in ('stock', *TRACED):
        selection = [r for r in comparisons if r['profile'] == mode]
        counts[mode] = dict(passed=sum(r['status'] == 'passed' for r in selection),
                            total=len(selection), violations=sum(r['violations'] for r in selection))
    salida(out/'summary.json', dict(vtk=counts, tolerance=TOLERANCE, replayed_arrays=len(checks),
           replayed_values=sum(r['values'] for r in checks), projected_systems=len(tables['cross']),
           native_corners=len(native), matched_controls=matched_design(tables), diagnostic_only=True))


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('data', type=Path)
    parser.add_argument('output')
    parser.add_argument('--kernel', choices=KERNELS, help='Internal worker selection')
    options = parser.parse_args()
    if options.kernel:
        exigir(options.output in ('factor', 'inverse'), 'Missing worker phase')
        worker(options.data, options.output, options.kernel)
    else:
        run(options.data, Path(options.output))
