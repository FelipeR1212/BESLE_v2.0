"""Test whether the original P0 stress and strain intervals can coexist.

This is a necessary condition for physical consistency of the stored fields,
not an alternative gate. Material_9 is diagonal and the VTK stores tensor
strain. Even if both fields move anywhere in their component tolerances,
the corrected stress prediction must still intersect the stress interval.
We allow a further component tolerance on that constitutive relation.
An empty intersection rules out a match. Overlap alone cannot certify one.
"""
from argparse import ArgumentParser
from contextlib import ExitStack
from itertools import combinations
from pathlib import Path

import numpy as np

from acceptance import TOLERANCE
from audit_e945c4c.lectura import exigir, salida, tabla, vtk
from check_reference_fields import p0_stiffness
from guide_review import ARCHIVES, STEPS, rank_inputs, read_manifest
from p0_kernel_pairs import distinct, opened, stress_positions, threshold
from p0_precision import geometry


def interval(x):
    """Outward bound including rounding of the comparator's binary64 subtraction."""
    exigir(x.dtype == np.float64 and np.isfinite(x).all(), 'Expected finite binary64 field')
    radius = np.nextafter(threshold(x), np.inf)
    return np.nextafter(x-radius, -np.inf), np.nextafter(x+radius, np.inf)


def separation(a, b):
    """Positive gap rounded down, or zero when the closed intervals overlap."""
    return np.maximum(0., np.nextafter(np.maximum(a[0]-b[1], b[0]-a[1]), -np.inf))


def incompatibility(stress, strain, coefficient):
    """Upper bound the extra stress tolerance over the entire admissible range."""
    exigir(stress.shape == strain.shape and coefficient > 0, 'Paired diagonal material required')
    s0, s1 = interval(stress)
    e0, e1 = interval(strain)
    radius = np.nextafter(threshold(np.maximum(abs(s0), abs(s1))), np.inf)
    extended = (np.nextafter(s0-radius, -np.inf), np.nextafter(s1+radius, np.inf))
    prediction = (np.nextafter(e0*coefficient, -np.inf), np.nextafter(e1*coefficient, np.inf))
    return separation(extended, prediction)


def inspect_step(fields, coefficient, step, source, case):
    s, e = fields['Sigma_ij'], fields['Epsilon_ij']
    gap = incompatibility(s, e, coefficient)
    mask = gap > 0
    i, j = np.unravel_index(gap.argmax(), gap.shape)
    return dict(source=source, case=case, step=step, entries=gap.size,
                excluded_normal=int(mask[:, :3].sum()), excluded_shear=int(mask[:, 3:].sum()),
                max_gap_mpa=float(gap.max()), row=int(i)+1, component=int(j)+1,
                stress_mpa=float(s[i, j]), strain=float(e[i, j]),
                predicted_mpa=float(coefficient*e[i, j]))


def compare_ranks(series, ids, results):
    """Report rank and host variation together. Both change in the 2 vs 4 pair."""
    xyz, vertex, _ = ids
    names = [('published2', 'published4')]
    names += list(combinations(('candidate2', 'candidate4', 'candidate8'), 2))
    names += [('earlier', 'candidate'+str(n)) for n in (2, 4, 8)]
    sites = {key: set() for key in names}
    disjoint = {key: set() for key in names}
    c = p0_stiffness()
    exigir(np.array_equal(c, np.eye(6)*200000.), 'Expected diagonal P0 material')
    for case, count in STEPS.items():
        for step in range(1, count+1):
            file = f'Results_{step}.vtk'
            values = {}
            for source, cases in series.items():
                archive, path = cases[case]
                v = vtk(archive.read(path+file), 1440, file)
                exigir(abs(v['POINTS']-v['Disp']-xyz).max() < 1.e-15, 'Unmatched vertex order')
                results['bounds'].append(inspect_step(v, c[0, 0], step, source, case))
                values[source] = v['Sigma_ij']
            if case == 'edited':
                for a, b in names:
                    s, t = values[a], values[b]
                    bad = stress_positions(s, t, step)
                    gap = separation(interval(s), interval(t))
                    sites[a, b].update(bad)
                    for _, row, col in sorted(bad):
                        i, j = row-1, col-1
                        if gap[i, j] > 0:
                            disjoint[a, b].add((step, row, col))
                        results['positions'].append(dict(reference=a, next_run=b, step=step,
                            row=row, component=col, vertex_region=int(vertex[i])+1,
                            first_mpa=float(s[i, j]), second_mpa=float(t[i, j]),
                            min_gap_mpa=float(gap[i, j])))
    anchor = sites['earlier', 'candidate2']
    for a, b in names:
        p = sites[a, b]
        results['variation'].append(dict(reference=a, next_run=b, excesses=len(p),
            disjoint=len(disjoint[a, b]), unique_vertex_step_component=len(distinct(p, vertex)),
            also_in_early_vs_candidate2=len(p & anchor), outside_early_vs_candidate2=len(p-anchor)))


def run(data, manifest, out):
    out.mkdir(parents=True, exist_ok=False)
    tables = dict(bounds=[], positions=[], variation=[], totals=[])
    with ExitStack() as stack:
        series = {}
        for n, spec in read_manifest(manifest).items():
            _, _, obs = rank_inputs(opened(stack, data, spec), int(n), [])
            for product in ('published', 'candidate'):
                if all((product, case) in obs for case in STEPS):
                    series[product+n] = {case: obs[product, case] for case in STEPS}
        early = opened(stack, data, ARCHIVES['earlier'])
        series['earlier'] = dict(quick=(early, 'packaging-tests/installed-results/'),
                            edited=(early, 'packaging-tests/runtime-edit/modified-results/'))
        compare_ranks(series, geometry(), tables)
    for source in series:
        for case, count in STEPS.items():
            rows = [r for r in tables['bounds'] if r['source'] == source and r['case'] == case]
            exigir(len(rows) == count, 'Incomplete bounds')
            totals = {key: sum(r[key] for r in rows) for key in ('entries','excluded_normal','excluded_shear')}
            top = max(rows, key=lambda r: r['max_gap_mpa'])
            tables['totals'].append(dict(source=source, case=case, **totals,
                steps_with_exclusion=sum(r['max_gap_mpa'] > 0 for r in rows),
                max_gap_mpa=top['max_gap_mpa'], step=top['step'], row=top['row'], component=top['component']))
    for key, rows in tables.items():
        tabla(out/(key+'.csv'), rows)
    salida(out/'summary.json', dict(tolerance=TOLERANCE, diagnostic_only=True, stress_unit='MPa',
        stiffness_mpa=float(p0_stiffness()[0, 0]), includes_material_tolerance=True,
        excluded_pairs_are_lower_bounds=True, unavailable=['published8']))


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    for arg in ('data', 'manifest', 'out'):
        parser.add_argument(arg, type=Path)
    run(**vars(parser.parse_args()))
