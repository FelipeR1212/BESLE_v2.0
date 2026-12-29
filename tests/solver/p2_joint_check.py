"""Necessary conditions for the two installed P2 means and the fixed Linux VTK.

Only n4 has a cross-platform test in acceptance.py. Keep the nominal cube
split for all six results separate from the two norm-based exclusions.
"""
from argparse import ArgumentParser
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
from zipfile import ZipFile

from acceptance import TOLERANCE
from audit_e945c4c.lectura import NUM, exigir, fichero, salida, tabla, vtk
from p2_sampling import read_fields, sample
from replay_109 import pins

H = Q(1, 400)                  # nominal edge, metres
PAD = Q(1, 10**15)             # outward allowance for coordinate/mean arithmetic
MASK = Q(1, 10**10)             # strict original-face check in measure_face
UNIT = 10**6


def average(values):
    return sum(values, Q(0)) / len(values)


def parts(raw):
    """Check the lattice and split 144 loaded rows by their parent triangle."""
    report = sample(raw)
    _, fields, cells = read_fields(raw)
    p, u = fields["POINTS"], fields["Disp"]
    xyz = [tuple(Q(a)-Q(b) for a, b in zip(point, delta)) for point, delta in zip(p, u)]
    grid = [tuple(round(c/H) for c in v) for v in xyz]
    exigir(all(0 <= k <= 4 and abs(x-k*H) < PAD
               for v, g in zip(xyz, grid) for x, k in zip(v, g)), "off-lattice geometry")
    loaded = {i for i, v in enumerate(grid) if v[0] == 4}
    surface = set()
    for cell in cells:
        if set(cell) <= loaded:
            (_, y, z), (_, a, b), (_, c, d) = (grid[i] for i in cell)
            exigir(abs((a-y)*(d-z)-(c-y)*(b-z)) == 1 and
                   max(abs(a-y), abs(b-z), abs(c-y), abs(d-z)) == 1, "triangle dimensions")
            surface.update(cell)
    exigir(len(loaded) == 144 and len(surface) == 96, "P2 split")
    face, sides = [[Q(u[i][0]) for i in sorted(group)] for group in (surface, loaded-surface)]
    exigir(max(map(abs, face+sides)) < Q(1, 100000) and
           abs(average(face)-Q(report["area"]["measured_m"])) < PAD and
           abs(average(face+sides)-Q(report["historical_mean"]["measured_m"])) < PAD,
           "nominal split and P2 measurements disagree")
    return report, face, sides


def thresholds(report):
    g, a = report["historical_mean"], report["area"]
    return (Q(g["target_m"])*(1-Q(g["limit"])) - PAD,
            Q(a["target_m"])*(1+Q(a["limit"])) + PAD)


def norm_budget(raw):
    """Bound the norm over all numeric tokens, including the header and indices."""
    parsed = vtk(raw, 576, "Results.vtk")
    vals = [float(t.replace("D", "E").replace("d", "e")) for t in NUM.findall(raw.decode("ascii"))]
    exigir(len(vals) == sum(a.size for a in parsed.values()) == 11919, "VTK token count")
    norm_sq = sum(Q(v)**2 for v in vals)
    # For 11919 nonnegative squares the binary64 accumulation errors on
    # both sides are below 1e-9 relative (see README). Round up again to pm.
    limit = Q(TOLERANCE["max_relative_l2"]) * (1 + Q(1, 10**9))
    square_pm = norm_sq * limit**2 * 10**24
    budget = Q(1 + isqrt(square_pm.numerator // square_pm.denominator), 10**12)
    exigir(budget**2 > norm_sq * limit**2, "inward L2 budget")
    return len(vals), budget


def necessary_norm_squared(g, a, delta):
    """Whole-face mean increase >= g, 96-row increase <= a, point slack delta."""
    # For any 96 + 48 values of overall mean d and first-group mean r,
    # sum(x**2) >= 96*r**2 + 48*(3*d-2*r)**2 = 144*d**2 + 288*(d-r)**2.
    # Apply to displacement and POINTS changes, allowing their difference.
    exigir(delta >= 0, "negative coordinate slack")
    return (144*max(0, g)**2 + 288*max(0, g-a)**2 +
            144*max(0, g-delta)**2 + 288*max(0, g-a-2*delta)**2)


def check_linux(raw):
    report, face, sides = parts(raw)
    lower, upper = thresholds(report)
    tokens, budget = norm_budget(raw)
    # No other row can enter the 1e-8 or 1e-10 mask within this norm.
    # Both masks require 144 rows. Integer connectivity must also stay fixed.
    movement = 2*budget + 2*PAD
    exigir(budget < Q(1, 10**6) and movement + Q(1, 10**8) < H, "mask is not locked")
    # Each initial Y/Z edge coordinate changes by at most 2*movement.
    # Expand the 2x2 determinant around the nominal right triangle.
    t = 2*movement/H
    rho = 4*t + 2*t**2 + Q(1, 10**12)
    exigir(rho < 1, "unbounded triangle reweighting")
    # If the weighted mean is <= upper, the equal-row mean is at most
    # upper + rho*mean(|u_new-upper|). Cauchy bounds mean(|du|) by B/sqrt(96).
    # Use 9 < sqrt(96) to keep an outward rational bound.
    extra = rho * (average([abs(v-upper) for v in face]) + budget/9)
    g = lower-average(face+sides)
    a = upper+extra-average(face)
    required_sq = necessary_norm_squared(g, a, MASK+3*PAD)
    return dict(sha256=report["sha256"], tokens=tokens, face_locked=True,
                sample_um=report["sample_um"], area_um=report["area_um"],
                max_relative_triangle_change=float(rho), mean_weight_slack_um=float(extra*UNIT),
                minimum_sample_increase_um=float(g*UNIT), max_surface_increase_um=float(a*UNIT),
                norm_budget_mixed_units=float(budget),
                required_norm_lower_mixed_units=float(required_sq)**0.5,
                squared_ratio_lower=float(required_sq/budget**2),
                excluded_by_l2_and_means=required_sq > budget**2)


def check_installed(raw):
    report, face, sides = parts(raw)
    lower, upper = thresholds(report)
    # The nominal equal-area fixture has S = (2*F + E)/3.
    return dict(sha256=report["sha256"], sample_um=report["sample_um"],
                surface96_um=float(average(face)*UNIT), adjacent48_um=float(average(sides)*UNIT),
                area_um=report["area_um"], maximum_um=report["maximum_um"],
                area_status=report["area"]["status"], guide_status=report["historical_mean"]["status"],
                guide_lower_um=float(lower*UNIT), area_upper_um=float(upper*UNIT),
                nominal_adjacent48_min_um=float((3*lower-2*upper)*UNIT))


def run(data, output):
    spec = pins()
    linux, installed = [], []
    for which, prefix, ranks, check, rows in (
            ("solver-linux", "", (4,), check_linux, linux),
            ("candidate", "packaging-tests/", (2, 4, 8), check_installed, installed)):
        item = spec[which]
        path = data/item["name"]
        exigir(fichero(path) == item["sha256"], path.name)
        with ZipFile(path) as z:
            exigir(len(set(z.namelist())) == len(z.namelist()), "duplicate ZIP paths")
            for n in ranks:
                for mode in "AB":
                    key = f"n{n}/P2{mode}"
                    raw = z.read(f"{prefix}reference/{key}/Results/Results.vtk")
                    rows.append(dict(case=key, **check(raw)))
    output.mkdir(parents=True, exist_ok=False)
    tabla(output/"linux.csv", linux)
    tabla(output/"installed.csv", installed)
    salida(output/"summary.json", dict(archives={k:spec[k] for k in ("solver-linux", "candidate")},
           tolerances=TOLERANCE, scope="Fixed Linux VTK and original BESLE layout at n4 only",
           linux=linux, installed=installed))
    for row in linux:
        print(row["case"], "excluded by L2 and both means", row["excluded_by_l2_and_means"])
    return int(any(r["guide_status"] != "passed" or r["area_status"] != "passed" for r in installed))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path)
    parser.add_argument("output", type=Path)
    raise SystemExit(run(**vars(parser.parse_args())))
