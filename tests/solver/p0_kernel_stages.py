"""Cross LAPACK factorization and inversion on identical historical P0 matrices.

The probe data are Windows outputs. The controlled LAPACK experiment runs
on the local machine. No installed or archived results are replaced.
"""
from argparse import ArgumentParser
from contextlib import ExitStack
from itertools import combinations
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np

from audit_e945c4c.lectura import exigir, fichero, huella, salida, tabla
from migration_factors import METHODS, solve_one
from p0_inverse_check import replay, tolerance, unpack
from p0_dispatch_check import vertex_rows
from p0_kernel_pairs import PINS, endpoints, opened, read_step
from p0_precision import geometry
from p0_series_check import read_series, STEPS

KERNELS = ('Sandybridge', 'Haswell', 'SkylakeX')
PROFILES = METHODS
LABELS = [(tag, step) for tag in ('a', 'b') for step in STEPS]


def prepare(data, temp):
    groups = geometry()[2]
    records = []
    with ExitStack() as stack:
        _, cfg = endpoints(stack, data)
        for tag in ('a', 'b'):
            item = PINS['traces'][tag]
            z = opened(stack, data, item)
            sources = {}
            host, traces = read_series(z, cfg, sources)
            for step in STEPS:
                raw = traces['history'][step]
                weights, a, inverse, loads, _ = unpack(raw)
                print('Rational check', tag, step, flush=True)
                proj, _ = replay(raw, groups)
                exact, applied, recorded = proj.astype(np.float64)
                fields, digest = read_step(sources['history-trace'], f'Results_{step}.vtk', {})
                gap = float(abs(recorded-fields['Sigma_ij']).max())
                exigir(gap < 1.e-11, 'Unexpected projection error in Windows trace')
                records.append(dict(tag=tag, step=step, cpu=host['cpu'], windows_kernel=host['kernel'],
                    trace_sha256=huella(raw), vtk_sha256=digest, recorded_error_MPa=gap))
                np.savez(temp/f'{tag}{step}.npz', a=a, inv=inverse, b=loads, w=weights, exact=exact, applied=applied)
    return records


def array_hash(a):
    return huella(a.tobytes(order='C'))


def worker(temp, phase, requested):
    check_cpu()
    import scipy
    from scipy.linalg.lapack import dgetrf, dgetri
    from threadpoolctl import threadpool_info
    libs = []
    for info in threadpool_info():
        if info['user_api'] == 'blas':
            p = Path(info['filepath'])
            libs.append(dict(name=p.name, sha256=fichero(p), version=info['version'],
                             threads=info['num_threads'], kernel=info.get('architecture'), api=info['internal_api']))
    exigir(libs and all(r['threads'] == 1 and r['kernel'] == requested and r['api'] == 'openblas'
                        for r in libs), ('Kernel unavailable. Check the actual BLAS before using these labels.', libs))
    records = []
    for tag, step in LABELS:
        base = tag+str(step)
        with np.load(temp/(base+'.npz'), allow_pickle=False) as inputs:
            a, b = inputs['a'], inputs['b']
        exigir(a.shape == (480, 15, 15) and b.shape == (480, 15, 3), 'Local equation shapes')
        record = dict(batch=base, matrices=array_hash(a), rhs=array_hash(b))
        if phase == 'factor':
            lu, piv = [], []
            controls = {k:[] for k in PROFILES}
            for mat, rhs in zip(a, b, strict=True):
                f, p, code = dgetrf(mat.copy(order='F'))
                exigir(code == 0 and np.isfinite(f).all(), 'DGETRF')
                lu.append(f)
                piv.append(p)
                for variant in PROFILES:
                    controls[variant].append(solve_one(mat, rhs, variant)[0][:6])
            payload = dict(lu=np.array(lu), piv=np.array(piv), **{k:np.array(v) for k, v in controls.items()})
            record.update({k:array_hash(v) for k, v in payload.items()})
            np.savez(temp/(base+requested+'.npz'), **payload)
        else:
            exigir(phase == 'inverse', 'Unknown phase')
            for factor in KERNELS:
                with np.load(temp/(base+factor+'.npz'), allow_pickle=False) as info:
                    lu, piv = info['lu'], info['piv']
                values = []
                for f, p in zip(lu, piv, strict=True):
                    v, code = dgetri(f.copy(order='F'), p.copy(), lwork=15)
                    exigir(code == 0 and np.isfinite(v).all(), 'DGETRI')
                    values.append(v)
                out = np.array(values)
                record[factor] = dict(lu=array_hash(lu), piv=array_hash(piv), inverse=array_hash(out))
                np.save(temp/(base+factor+requested+'.npy'), out, allow_pickle=False)
        records.append(record)
    salida(temp/(phase+requested+'.json'), dict(requested=requested, libs=libs, phase=phase, records=records,
            python=platform.python_version(), system=platform.system(), machine=platform.machine(),
            scipy=scipy.__version__, numpy=np.__version__, interpreter=fichero(Path(sys.executable))))


def check_cpu():
    # Avoid requesting a kernel whose instructions are not available to this OS.
    from numpy._core._multiarray_umath import __cpu_features__ as features
    exigir(all(features.get(k) for k in ('AVX', 'AVX2', 'FMA3', 'AVX512_SKX')),
           'Need AVX, AVX2, FMA3 and AVX512_SKX for the three local kernels')


def execute_workers(temp):
    check_cpu()
    records = {}
    for phase in ('factor', 'inverse'):
        for kernel in KERNELS:
            env = dict(os.environ, OPENBLAS_CORETYPE=kernel, OPENBLAS_NUM_THREADS='1',
                       OMP_NUM_THREADS='1', MKL_NUM_THREADS='1', GOTO_NUM_THREADS='1')
            print(phase, kernel, flush=True)
            subprocess.run([sys.executable, __file__, 'worker', str(temp), phase, kernel], env=env, check=True)
            records[phase+kernel] = json.loads((temp/(phase+kernel+'.json')).read_bytes())
    return records


def integers(values):
    """Represent a finite binary64 array as integer numerators over 2**shift."""
    exigir(values.dtype == np.float64 and np.isfinite(values).all() and values.size, 'Finite doubles required')
    ratios = [float(x).as_integer_ratio() for x in values.flat]
    shift = max(d.bit_length() for _, d in ratios) - 1
    nums = [n << (shift + 1 - d.bit_length()) for n, d in ratios]
    return np.asarray(nums, dtype=object).reshape(values.shape), shift


def project(groups, weights, values, rhs=None):
    """Round once after optional inverse application, interpolation and regional averaging."""
    w, sw = integers(weights)
    x, sx = integers(values[:, :6, :])
    if rhs is not None:
        b, sb = integers(rhs)
        exigir(b.shape == (len(x), 15, 3) and x.shape[1:] == (6, 15), 'Local matrix shape')
        x = x @ b
        sx += sb
    exigir(w.shape == (3, 3) and x.shape[1:] == (6, 3), 'Nodal field shape')
    nodes = (w @ x.transpose(0, 2, 1)).reshape(-1, 6)
    projected = np.full(nodes.shape, np.nan)
    for rows in groups:
        denom = (len(rows) * 1_000_000) << (sx + sw)
        projected[rows] = [int(v)/denom for v in nodes[rows].sum(axis=0)]
    exigir(np.isfinite(projected).all(), 'Missing or nonfinite projection')
    return projected


def identical(x, y):
    """Count entire matrices or pivot vectors, preserving signed zeros."""
    exigir(x.shape == y.shape and x.dtype == y.dtype, 'Mismatched batch')

    def bits(a):
        return np.ascontiguousarray(a).view(np.uint8).reshape(len(a), -1)

    return int((bits(x) == bits(y)).all(axis=1).sum())


def check_workers(workers):
    baseline = None
    for phase in ('factor', 'inverse'):
        for kernel in KERNELS:
            entry = workers[phase+kernel]
            exigir(entry['phase'] == phase and entry['requested'] == kernel, 'Worker label')
            libs = entry['libs']
            exigir(libs and all(r['kernel'] == kernel and r['threads'] == 1 and r['api'] == 'openblas'
                               for r in libs), 'Effective kernel')
            signature = (sorted((r['name'], r['version'], r['sha256']) for r in libs),
                         entry['interpreter'], entry['scipy'], entry['numpy'])
            if baseline is None:
                baseline = signature
            exigir(signature == baseline, 'Changed numerical environment')
            exigir([r['batch'] for r in entry['records']] == [t+str(s) for t, s in LABELS], 'Coverage')


def read_arrays(temp, workers, index, batch, a, b):
    inputs = (array_hash(a), array_hash(b))
    factors, invs = {}, {}
    for kernel in KERNELS:
        f = workers['factor'+kernel]['records'][index]
        g = workers['inverse'+kernel]['records'][index]
        exigir(all((r['matrices'], r['rhs']) == inputs for r in (f, g)), 'Different equations')
        with np.load(temp/(batch+kernel+'.npz'), allow_pickle=False) as archive:
            factors[kernel] = {k: archive[k] for k in ('lu', 'piv', *PROFILES)}
        for name, values in factors[kernel].items():
            exigir(array_hash(values) == f[name], 'Changed '+name)
        for other in KERNELS:
            r = workers['inverse'+other]['records'][index][kernel]
            exigir((r['lu'], r['piv']) == (f['lu'], f['piv']), 'DGETRI input changed')
            v = np.load(temp/(batch+kernel+other+'.npy'), allow_pickle=False)
            exigir(v.shape == a.shape and r['inverse'] == array_hash(v), 'Inverse output changed')
            invs[kernel, other] = v
    return factors, invs


def positions(data):
    xyz, ids, _ = geometry()
    sites = {}
    with ExitStack() as stack:
        series, _ = endpoints(stack, data)
        for step in STEPS:
            fields = [read_step(series[k], f'Results_{step}.vtk', {})[0] for k in ('archive', 'candidate')]
            rows = vertex_rows(*fields, ids, xyz)
            exigir(all(v['field'] == 'Sigma_ij' for v in rows), 'Stress positions')
            sites[step] = rows
    exigir(sum(map(len, sites.values())) == 13 and
           sum(len(v['rows']) for vs in sites.values() for v in vs) == 68, 'Pinned P0 locations')
    return sites


def metrics(delta, radius, mask, ids):
    exigir(delta.shape == mask.shape == radius.shape and np.isfinite(delta).all()
           and (radius > 0).all() and np.isfinite(radius).all(), 'Invalid comparison')
    bad = abs(delta) > radius
    r, c = np.nonzero(bad)
    return dict(excess=int(bad.sum()), sites=len(set(zip(ids[r], c))), shared=int((bad & mask).sum()),
                additional=int((bad & ~mask).sum()), absent=int((~bad & mask).sum()),
                max_ratio=float((abs(delta)/radius).max()))


def contrasts(fields):
    """Change only the named stage or form a two-stage contrast."""
    for left, right in combinations(KERNELS, 2):
        for fixed in KERNELS:
            yield 'DGETRF', left, right, fixed, fields[right, fixed] - fields[left, fixed]
            yield 'DGETRI', left, right, fixed, fields[fixed, right] - fields[fixed, left]
        yield 'both', left, right, '', fields[right, right] - fields[left, left]
        yield 'interaction', left, right, '', ((fields[right, right] - fields[right, left])
                                                - (fields[left, right] - fields[left, left]))


def analyze(data, temp, output, windows, workers):
    check_workers(workers)
    sites = positions(data)
    _, ids, groups = geometry()
    rows, pairs, details, matches, local_sites = [], [], [], [], []
    exigir(len(windows) == len(LABELS), 'Windows coverage')
    for index, (tag, step) in enumerate(LABELS):
        ref = windows[index]
        exigir((ref['tag'], ref['step']) == (tag, step), 'Windows trace order')
        key = dict(tag=tag, step=step, windows_kernel=ref['windows_kernel'])
        batch = tag+str(step)
        with np.load(temp/(batch+'.npz'), allow_pickle=False) as packet:
            a, b, w, inv, exact, applied = [packet[k] for k in ('a', 'b', 'w', 'inv', 'exact', 'applied')]
        factors, invs = read_arrays(temp, workers, index, batch, a, b)
        exigir(np.array_equal(project(groups, w, inv, b), applied), 'Rational cross-check')
        radius = tolerance(exact)
        mask = np.zeros_like(exact, dtype=bool)
        for site in sites[step]:
            mask[np.array(site['rows'])-1, site['component']-1] = True
        for left, right in combinations(KERNELS, 2):
            matches.append(dict(**key, left=left, right=right, count=len(a), **{
                k: identical(factors[left][k], factors[right][k]) for k in ('lu', 'piv', *PROFILES)}))

        def record_field(field, method, factor, inverter='', same=''):
            label = dict(**key, method=method, factor=factor, inverter=inverter)
            rows.append(dict(**label, identical_inverses=same, **metrics(field-exact, radius, mask, ids)))
            for v in sites[step]:
                i = (v['rows'][0]-1, v['component']-1)
                local_sites.append(dict(**label, region=v['region'], vertex=v['vertex_id'], tensor=v['tensor'],
                    count=len(v['rows']), archive_MPa=v['reference'], installed_MPa=v['candidate'],
                    exact_MPa=exact[i], calculated_MPa=field[i], limit_MPa=radius[i],
                    signed_radii=(field[i]-exact[i])/radius[i]))

        fields = {}
        for (factor, inverter), v in invs.items():
            field = project(groups, w, v, b)
            fields[factor, inverter] = field
            record_field(field, 'inverse-exact-product', factor, inverter, identical(v, inv))
        for kernel, f in factors.items():
            for method in PROFILES:
                field = project(groups, w, f[method])
                record_field(field, method, kernel)
        for stage, left, right, fixed, delta in contrasts(fields):
            label = dict(**key, stage=stage, left=left, right=right, fixed=fixed)
            pairs.append(dict(**label, **metrics(delta, radius, mask, ids)))
            for v in sites[step]:
                i = (v['rows'][0]-1, v['component']-1)
                details.append(dict(**label, region=v['region'], vertex=v['vertex_id'], tensor=v['tensor'],
                                    count=len(v['rows']), exact_MPa=exact[i], limit_MPa=radius[i],
                                    delta_MPa=delta[i], signed_radii=delta[i]/radius[i]))
    n_methods = len(KERNELS)**2 + len(KERNELS)*len(PROFILES)
    exigir(len(rows) == len(LABELS)*n_methods and len(local_sites) == 2*13*n_methods and
           len(pairs) == len(LABELS)*24 and len(details) == 2*13*24, 'Experiment coverage')
    tabla(output/'fields.csv', rows)
    tabla(output/'contrasts.csv', pairs)
    tabla(output/'sites.csv', details)
    tabla(output/'field_sites.csv', local_sites)
    tabla(output/'identical.csv', matches)
    summary = dict(sources=PINS['traces'], steps=list(STEPS), recorded_matrices=480*len(windows),
                   comparisons_per_method=1440*6*len(windows), historical_positions_per_trace=68,
                   traces={}, acceptance='diagnostic only')
    for tag in ('a', 'b'):
        group = [r for r in rows if r['tag'] == tag]
        summary['traces'][tag] = dict(
            matching_paths=[[f, k] for f in KERNELS for k in KERNELS if
                            sum(r['identical_inverses'] for r in group
                                if r['factor'] == f and r['inverter'] == k) == 480*len(STEPS)],
            excess={m:[sum(r['excess'] for r in group if r['method'] == m and r['factor'] == k)
                       for k in KERNELS] for m in PROFILES}, kernel_order=list(KERNELS))
    salida(output/'summary.json', summary)
    return summary


def main():
    if sys.argv[1:2] == ['worker']:
        worker(Path(sys.argv[2]), sys.argv[3], sys.argv[4])
        return
    p = ArgumentParser(description=__doc__)
    p.add_argument('data', type=Path)
    p.add_argument('output', type=Path)
    args = p.parse_args()
    check_cpu()
    args.output.mkdir(parents=True, exist_ok=False)
    with TemporaryDirectory() as folder:
        temp = Path(folder)
        windows = prepare(args.data, temp)
        salida(args.output/'windows.json', windows)
        workers = execute_workers(temp)
        salida(args.output/'workers.json', workers)
        summary = analyze(args.data, temp, args.output, windows, workers)
        print(summary['traces'])


if __name__ == '__main__':
    main()
