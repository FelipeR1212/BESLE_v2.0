"""Finite-sample bounds for the loaded P2 face, independent of how a mask is chosen.

All comparisons here use the stored binary64 X displacement in metres.
The historical acceptance check always applies to the entire undeformed face.
"""
from argparse import ArgumentParser
from fractions import Fraction
import json
import math
from pathlib import Path

from acceptance import guide
from p2_face import measure_face
from group_cases import cube
from p2_sampling import FIXTURE, geometry, read_fields, vertex

MICRO = 10**6
TARGET = Fraction(4926, 1000)
LOW, HIGH = TARGET * Fraction(199, 200), TARGET * Fraction(201, 200)
# Include both ties to give a conservative bound for rounding to 0.001 um.
ROUND_LOW = TARGET - Fraction(1, 2000)
ROUND_HIGH = TARGET + Fraction(1, 2000)


def bounds(values_um):
    """A prefix of descending values maximizes the sum at fixed cardinality.

    Check the lower threshold only after proving the upper threshold is
    inactive. For an equal-weight sample with at least one non-peak row,
    the greatest possible average uses every peak and the best other row.
    """
    values = sorted((Fraction(x) for x in values_um), reverse=True)
    if len(values) < 2 or values[0] == values[-1]:
        raise ValueError('Need at least two distinct displacements')
    peak = values[0]
    if not ROUND_LOW <= peak <= ROUND_HIGH or peak > HIGH:
        raise ValueError('This peak cannot be analysed with the P2 rounding bound')
    copies = values.count(peak)
    runner_up = values[copies]
    mixed = (copies*peak + runner_up)/(copies+1)
    lower_weight = max(Fraction(0), (ROUND_LOW-runner_up)/(peak-runner_up))
    cumulative = Fraction(0)
    upper = []
    for n, x in enumerate(values, 1):
        cumulative += x
        upper.append(cumulative/n)
    within = sum(x >= LOW for x in upper)
    rounded = sum(x >= ROUND_LOW for x in upper)
    return dict(rows=len(values), peaks=copies, peak_um=float(peak), next_um=float(runner_up),
                max_rows_within_tolerance=within, max_rows_rounding_band=rounded,
                best_within_um=float(upper[within-1]),
                best_one_more_um=float(upper[within]) if within < len(values) else None,
                best_including_nonpeak_um=float(mixed), only_peaks_can_round=mixed < ROUND_LOW,
                min_peak_weight_for_rounding=float(lower_weight),
                mean_um=float(upper[-1]), mean_pass=LOW <= upper[-1] <= HIGH)


def inspect(raw):
    """Measure on the initial loaded face. Deformed-X windows are diagnostics."""
    tokens, fields, cells = read_fields(raw)
    xyz, u = fields['POINTS'], fields['Disp']
    info = measure_face(tokens, xyz, u)
    initial = [vertex(a-b for a, b in zip(p, d)) for p, d in zip(xyz, u)]
    points, triangles, _ = cube(FIXTURE)
    points = [tuple(x*.001 for x in p) for p in points]
    reference = [tuple(j-1 for j in t) for t in triangles]
    observed = geometry(initial, cells)
    for _ in range(4):
        if geometry(points, reference) == observed:
            break
        points = [(x,.01-z,y) for x,y,z in points]
    else:
        raise ValueError('Unexpected mesh or plotting scale')
    rows = [i for i, p in enumerate(initial) if p[0] == .01]
    if len(rows) != 144 or len(set(initial[i] for i in rows)) != 25:
        raise ValueError('Expected the original P2 face with 144 entries and 25 vertices')
    values = [Fraction.from_float(u[i][0])*MICRO for i in rows]
    stat = bounds(values)
    peak = max(values)
    peak_ids = [i for i, v in zip(rows, values) if v == peak]
    locations = {initial[i] for i in peak_ids}
    if len(locations) != 1:
        raise ValueError('The maximum is shared by different vertices')
    position, = locations
    target = guide(info['sampled_mean_m'])
    if target['target_m'] != float(TARGET/MICRO) or target['limit'] != .005:
        raise ValueError('Guide parameters changed')
    if (target['status']=='passed') != stat['mean_pass']:
        raise ValueError('Gate and rational mean classification disagree')
    x_max = max(p[0] for p in xyz)
    for name, width in (('broad', 1.e-6), ('narrow', 1.e-8)):
        group = [i for i, p in enumerate(xyz) if abs(p[0]-x_max) < width]
        stat[name+'_rows'] = len(group)
        stat[name+'_vertices'] = len({initial[i] for i in group})
        stat[name+'_mean_um'] = math.fsum(u[i][0] for i in group)*MICRO/len(group)
        stat[name+'_full_face'] = group == rows
    stat.update(peak_rows=[i+1 for i in peak_ids], y_mm=position[1]*1000, z_mm=position[2]*1000,
                area_um=info['area_mean_m']*MICRO, vertices_um=info['mean_of_vertex_means_m']*MICRO,
                guide_relative_error=target['relative_error'], clamp_max_m=info['fixed_max_abs_m'])
    return stat


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('vtk', type=Path, nargs='+')
    args = parser.parse_args()
    results = [dict(path=str(p), **inspect(p.read_bytes())) for p in args.vtk]
    print(json.dumps(results, indent=2, allow_nan=False))
    raise SystemExit(int(any(not r['mean_pass'] for r in results)))
