"""Estimate the effect of the P0 shear change with independent Windows and Linux traces.

Re-solve 15 by 15 local systems at half and full shear coefficients with each
recorded right-hand side fixed. Compare changes to measured installer changes.
The two-rank probes do not contain the local matrices of either installer.
The result is diagnostic. Raw VTKs and the 109 acceptance checks are untouched.
"""
from argparse import ArgumentParser
from contextlib import ExitStack
import math
from pathlib import Path

import numpy as np

from audit_e945c4c.lectura import exigir, huella, norm2, salida, tabla, vtk
from guide_review import material, read_manifest, rank_inputs
from p0_kernel_pairs import opened, threshold
from p0_precision import check_probe, geometry
from profile_matrix import record

PROBES = {
    'windows': dict(name='17347857791-recovery-windows.zip',
                    sha256='c9b0891a7b7cc023e90d894c87f65f0b910cae30b7130c3342906c672e67f247'),
    'linux': dict(name='17348036884-recovery-linux.zip',
                  sha256='5fc8e9cd507c1da4e15ebcbe0bc87b25edfee658bbf99f4e414967ac3867e005'),
}
COMMIT = '923f60c6db001e0ad3b353b5015bd9eeed176181'
FIELDS = ('Sigma_ij', 'Epsilon_ij', 'sigma_VM')
E = 2.e11


def constitutive(factor):
    """Material_9, E=200 GPa, nu=0. Columns 9..14 are paired shear gradients."""
    exigir(factor in (0.5, 1.), 'Unexpected shear factor')
    a = np.zeros((6, 15))
    a[:, :6] = np.eye(6)
    a[:3, 6:9] = -np.eye(3)*E
    a[3:, 9:] = -np.repeat(np.eye(3), 2, axis=1)*(factor*E/2)
    return a


def solve_local(a, b, factor):
    """Balanced solve with three loads. Verify the normalized backward error."""
    exigir(a.ndim == 3 and a.shape[1:] == (15, 15) and b.shape == (len(a), 15, 3) and
           np.array_equal(a[:, :6], np.broadcast_to(constitutive(1.), a[:, :6].shape)) and
           not np.any(b[:, :6]), 'Unexpected constitutive block')
    m = a.copy()
    m[:, :6] = constitutive(factor)
    m[:, :, :6] *= E
    scaling = abs(m).max(axis=2, keepdims=True)
    exigir((scaling > 0).all(), 'Empty row')
    matrix, rhs = m/scaling, b/scaling
    x = np.linalg.solve(matrix, rhs)
    err = abs(matrix@x-rhs).max(axis=1)
    size = abs(matrix).sum(axis=2).max(axis=1)[:, None]*abs(x).max(axis=1) + abs(rhs).max(axis=1)
    exigir(np.isfinite(x).all() and np.all(err <= 1.e-13*size), 'Local equation residual')
    bound = np.divide(err, size, where=size > 0, out=np.zeros_like(size)).max()
    x[:, :6] *= E
    return x, float(bound)


def nodal(x, w, ids):
    """The solver computes von Mises before averaging by region and vertex."""
    def mean(values):
        data = values.reshape(len(ids), -1)
        total = np.zeros((int(ids.max())+1, data.shape[1]))
        np.add.at(total, ids, data)
        return (total/np.bincount(ids)[:, None])[ids]

    s = x[:, :6].transpose(0, 2, 1)
    g = x[:, 6:].transpose(0, 2, 1)
    tensor = np.concatenate([g[:, :, :3], (g[:, :, 3::2]+g[:, :, 4::2])/2], axis=2)
    vm = np.sqrt(.5*np.sum((s[:, :, :3]-s[:, :, [1, 2, 0]])**2, axis=2)+3*np.sum(s[:, :, 3:]**2, axis=2))
    return dict(Sigma_ij=mean(w@s)/1.e6, Epsilon_ij=mean(w@tensor), sigma_VM=mean(vm)/1.e6)


def bridge(old, new, half, full):
    """Use the same original reference radius for the raw and residual masks."""
    exigir(all(v.shape == old.shape and np.isfinite(v).all()
               for v in (old, new, half, full)), 'Invalid input shape or value')
    radius = threshold(old)
    observed = new-old
    residual = observed-(full-half)
    raw, after = abs(observed) > radius, abs(residual) > radius
    return dict(reference_sq=norm2(old), observed_sq=norm2(observed),
                residual_sq=norm2(residual), original=int(raw.sum()),
                remaining=int(after.sum()), common=int((raw & after).sum()),
                additional=int((after & ~raw).sum()),
                old_vs_half=int((abs(old-half) > radius).sum()),
                different_masks=int((after != (abs(old-half) > radius)).sum()),
                new_vs_full=int((abs(new-full) > radius).sum()),
                residual_max=float(abs(residual).max()))


def overall(old, new, changes):
    """Include all unmodeled differences in the norm and retain VTK metadata."""
    exigir(set(changes) == set(FIELDS) and set(old) == set(new) and
           all(np.array_equal(old[k], new[k]) for k in ('CELLS', 'CELL_TYPES', 'cabeceras')),
           'Different VTK structure')
    rest = sorted(set(old)-set(changes))
    base = math.fsum(norm2(new[k]-old[k]) for k in rest)
    extra = sum(int((abs(new[k]-old[k]) > threshold(old[k])).sum()) for k in rest)
    whole = dict(reference_sq=math.fsum(norm2(v) for v in old.values()))
    for key in ('observed_sq', 'residual_sq'):
        whole[key] = base+math.fsum(item[key] for item in changes.values())
    for key in ('original', 'remaining', 'common', 'additional'):
        whole[key] = (0 if key == 'additional' else extra)+sum(item[key] for item in changes.values())
    return whole


def localize(old, new, p, q, ids, label, tables):
    """Retain original VTK multiplicity and signs for each excess stress residual."""
    a, b = old['Sigma_ij'], new['Sigma_ij']
    radius = threshold(a)
    delta = b-a
    prediction = q['Sigma_ij']-p['Sigma_ij']
    remainder = delta-prediction
    left, right = material(old, .5), material(new, 1.)
    mask = abs(remainder) > radius
    for i, j in zip(*np.where(mask)):
        tables['locations'].append(dict(**label, row=int(i)+1, vertex_region=int(ids[i])+1,
            component=int(j)+1, old_mpa=float(a[i, j]), new_mpa=float(b[i, j]),
            radius_mpa=float(radius[i, j]), delta_mpa=float(delta[i, j]),
            shear_effect_mpa=float(prediction[i, j]), residual_mpa=float(remainder[i, j]),
            published_half_error_mpa=float(left[i, j]), candidate_full_error_mpa=float(right[i, j]),
            raw_excess=bool(abs(delta[i, j]) > radius[i, j]),
            published_half_excess=bool(abs(left[i, j]) > radius[i, j])))


def study(system, z, targets, tables):
    xyz, ids, _ = geometry()
    checks = check_probe(z)
    host = record(z, 'host.json')
    exigir(host['commit'] == COMMIT and host['system'].lower().startswith(system), 'Probe host')
    v = np.frombuffer(z.read('balanced-fixed/recovery.bin'), '<f8')
    exigir(len(v) == 99+200*480*252 and np.isfinite(v).all(), 'Trace length')
    a = np.empty((480, 15, 15))
    b = np.zeros((480, 15, 3))
    a[:, :6] = v[:90].reshape(6, 15, order='F')
    w = v[90:99].reshape(3, 3)
    for step, block in enumerate(v[99:].reshape(200, 480, 252), 1):
        a[:, 6:] = block[:, :135].reshape(-1, 15, 9).transpose(0, 2, 1)
        b[:, 6:] = block[:, 135:162].reshape(-1, 3, 9).transpose(0, 2, 1)
        half, e1 = solve_local(a, b, .5)
        full, e2 = solve_local(a, b, 1.)
        p, q = nodal(half, w, ids), nodal(full, w, ids)
        name = f'Results_{step}.vtk'
        original = z.read('balanced-fixed/Results/'+name)
        saved = vtk(original, 1440, name, dict(sha256=checks['balanced-fixed'][name]))
        recorded = nodal(block[:, 207:].reshape(-1, 3, 15).transpose(0, 2, 1), w, ids)
        for k in FIELDS:
            exigir(np.max(abs(saved[k]-recorded[k])) < 1.e-11, ('VTK export', k, step))
            exigir(np.max(abs(saved[k]-q[k])) < 1.e-10, ('Scaled solution', k, step))
        tables['reconstruction'].append(dict(system=system, step=step, half_residual=e1,
            full_residual=e2, **{k: float(abs(q[k]-saved[k]).max()) for k in FIELDS}))
        for ranks, pair in targets.items():
            old, new = [vtk(archive.read(prefix+name), 1440, name) for archive, prefix in pair]
            for f in (old, new):
                exigir(abs(f['POINTS']-f['Disp']-xyz).max() < 1.e-15, 'Row correspondence')
            label = dict(system=system, ranks=ranks, step=step)
            changes = {k: bridge(old[k], new[k], p[k], q[k]) for k in FIELDS}
            for k, item in changes.items():
                tables['deltas'].append(dict(**label, field=k, **item))
            tables['overall_steps'].append(dict(**label, field='all', **overall(old, new, changes)))
            localize(old, new, p, q, ids, label, tables)
    return dict(cpu=host['cpu'], trace=huella(v.tobytes()))


def collect(rows):
    expected = set(range(1, 201))
    keys = sorted({(r['system'], r['ranks'], r['field']) for r in rows})
    results = []
    for s, n, k in keys:
        group = [r for r in rows if (r['system'], r['ranks'], r['field']) == (s, n, k)]
        exigir(len(group) == 200 and {r['step'] for r in group} == expected, 'Incomplete field')
        a, b, c = [math.fsum(r[key] for r in group) for key in ('reference_sq', 'observed_sq', 'residual_sq')]
        exigir(a > 0 and b > 0, 'No signal for ratio')
        names = ['original', 'remaining', 'common', 'additional']
        if k != 'all':
            names.extend(('old_vs_half', 'new_vs_full', 'different_masks'))
        totals = {key: sum(r[key] for r in group) for key in names}
        results.append(dict(system=s, ranks=n, field=k, observed_l2=math.sqrt(b/a),
                            residual_l2=math.sqrt(c/a), residual_over_delta=math.sqrt(c/b), **totals))
    return results


def run(data, manifest, out):
    specs = read_manifest(manifest)
    out.mkdir(parents=True, exist_ok=False)
    tables = dict(reconstruction=[], deltas=[], overall_steps=[], locations=[])
    hosts, targets = {}, {}
    with ExitStack() as stack:
        for n, spec in specs.items():
            _, _, obs = rank_inputs(opened(stack, data, spec), int(n), [])
            if all((side, 'edited') in obs for side in ('published', 'candidate')):
                targets[int(n)] = [obs[side, 'edited'] for side in ('published', 'candidate')]
        exigir(set(targets) == {2, 4}, 'Unexpected paired trajectories')
        for system, pin in PROBES.items():
            print(system, flush=True)
            hosts[system] = study(system, opened(stack, data, pin), targets, tables)
    tables['totals'] = collect(tables['deltas'])
    tables['overall'] = collect(tables['overall_steps'])
    for row in tables['totals']:
        if row['field'] == 'Sigma_ij':
            sites = [r for r in tables['locations'] if all(r[k] == row[k] for k in ('system', 'ranks'))]
            exigir(len(sites) == row['remaining'], 'Unmatched stress residual')
    for key, rows in tables.items():
        if rows:
            tabla(out/(key+'.csv'), rows)
    salida(out/'summary.json', dict(probes=PROBES, hosts=hosts, targets=sorted(targets), source=COMMIT,
           systems_per_probe=96000, diagnostic_only=True, numpy=np.__version__))


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    for arg in ('data', 'manifest', 'out'):
        parser.add_argument(arg, type=Path)
    run(**vars(parser.parse_args()))
