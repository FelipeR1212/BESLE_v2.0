"""Area limits for any patch with a prescribed mean Ux on the nominal P2 face.

Linear interpolation inside each original triangle. This diagnostic can
bound arbitrary disconnected subsets with uniform area weights. It does
not specify how the guide sampled its result or modify the guide test.
"""
from argparse import ArgumentParser
from fractions import Fraction as Q
import json
from pathlib import Path

from p2_envelope import LOW, HIGH, ROUND_LOW, ROUND_HIGH, TARGET
from p2_sampling import read_fields, sample


def clip(triangle, t):
    """Area fraction with u>=t and integral of (u-t)+ per unit triangle area."""
    a, b, c = sorted(triangle)
    if t <= a:
        return Q(1), (a+b+c)/3-t
    if t >= c:
        return Q(0), Q(0)
    if t < b:
        removed = (t-a)**2 / ((b-a)*(c-a))
        return 1-removed, (a+b+c)/3-t + removed*(t-a)/3
    kept = (c-t)**2 / ((c-a)*(c-b))
    return kept, kept*(c-t)/3


def cap(triangles, target):
    """Enclose the maximum admissible fraction on equal-area triangles.

    For any patch S of mean at least g and any t<g,
    area(S)*(g-t) <= integral_S(u-t) <= integral_face(max(u-t,0)).
    The area above a level with conditional mean >= g is a lower bound.
    Bisection chooses witnesses. Every bound holds on its own, even at ties.
    """
    if not triangles or not all(len(c) == 3 for c in triangles):
        raise ValueError('Expected a nonempty triangulation')
    cells = [tuple(map(Q, c)) for c in triangles]
    target = Q(target)
    n = len(cells)
    minimum, peak = min(map(min, cells)), max(map(max, cells))
    if sum(map(sum, cells))/(3*n) >= target:
        return Q(1), Q(1), None
    if target >= peak:
        flat = sum(min(c) >= target for c in cells)
        return Q(flat, n), Q(flat, n), None
    left, right = minimum, target
    lower, upper, witness = Q(0), Q(1), None
    for _ in range(48):
        t = (left+right)/2
        area, integral = map(sum, zip(*(clip(c, t) for c in cells)))
        limit = integral / ((target-t)*n)
        if limit < upper:
            upper, witness = limit, t
        if integral >= area*(target-t):
            lower, right = max(lower, area/n), t
        else:
            left = t
        if lower > upper:
            raise ArithmeticError('Inconsistent surface bounds')
    return lower, upper, witness


def certificate(cells, target):
    low, high, t = cap(cells, target)
    units = 10**12
    return dict(minimum_mean_um=float(target), lower_parts_per_trillion=int(low*units),
                upper_parts_per_trillion=-((-high*units)//1),
                witness_um=str(t) if t is not None else None)


def inspect(raw):
    report = sample(raw)
    _, fields, elements = read_fields(raw)
    disp = fields['Disp']
    xyz = [[Q(a)-Q(b) for a, b in zip(p, d, strict=True)]
           for p, d in zip(fields['POINTS'], disp, strict=True)]
    grid = [[round(x*400) for x in p] for p in xyz]
    if any(abs(x-Q(j, 400)) > Q(1, 10**15)
           for p, q in zip(xyz, grid, strict=True) for x, j in zip(p, q, strict=True)):
        raise ValueError('Off-grid P2 mesh')
    cells = {}
    for number, cell in enumerate(elements, 1):
        if all(grid[i][0] == 4 for i in cell):
            (_, a, b), (_, c, d), (_, e, f) = (grid[i] for i in cell)
            if abs((c-a)*(f-b)-(d-b)*(e-a)) != 1:
                raise ValueError('Nonuniform P2 triangle')
            cells[number] = tuple(Q(disp[i][0])*10**6 for i in cell)
    if len(cells) != 32:
        raise ValueError('Incomplete P2 surface')
    means = {i: sum(x)/3 for i, x in cells.items()}
    mean = sum(means.values())/len(means)
    if abs(mean-Q(report['area_um'])) > Q(1, 10**10):
        raise ValueError('Area average disagrees with direct integration')
    best = max(means, key=means.get)
    values = list(cells.values())
    peak = max(map(max, values))
    if not (LOW <= ROUND_LOW <= peak <= ROUND_HIGH <= HIGH):
        raise ValueError('Expected a peak within the P2 rounding band')
    return dict(sha256=report['sha256'], cells=len(cells), mean_um=float(mean),
                sample_um=report['sample_um'], vertex_um=report['vertex_um'],
                peak_um=float(peak), peak_cell_mean_um=float(means[best]), cell=best,
                target_um=float(TARGET), whole_cells_excluded=means[best] < LOW,
                gap_um=float(LOW-means[best]), within_tolerance=certificate(values, LOW),
                rounds_to_target=certificate(values, ROUND_LOW))


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('vtk', type=Path, nargs='+')
    args = parser.parse_args()
    print(json.dumps([dict(path=str(p), **inspect(p.read_bytes())) for p in args.vtk],
                     indent=2, allow_nan=False))
