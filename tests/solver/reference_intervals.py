"""Read-only diagnostics for two fixed reference outputs or one fixed P2 face.

The usual directional comparison determines the exit code. A strictly positive
gap rules out simultaneous component agreement with both frozen references.
Overlap is only a necessary condition. It cannot establish a global L2 pass.
"""
import argparse
from fractions import Fraction
import json
from pathlib import Path

import numpy as np

from acceptance import TOLERANCE
from audit_e945c4c.lectura import comparar, huella, normalizar, vtk
from normal_series import P0_INPUT
from p2_sampling import FIELDS, read_fields, sample, vertex


def radius(x):
    return Fraction(TOLERANCE["atol"]) + Fraction(TOLERANCE["rtol"]) * abs(x)


def location_gaps(left, right):
    """Check the exact interval endpoints for each directional component failure."""
    for name in FIELDS:
        a, b = left[name], right[name]
        threshold = TOLERANCE["atol"] + TOLERANCE["rtol"] * abs(a)
        for i, j in zip(*np.where(abs(b-a) > threshold)):
            x, y = Fraction(float(a[i, j])), Fraction(float(b[i, j]))
            gap = abs(x-y) - radius(x) - radius(y)
            yield dict(field=name, row=int(i)+1, component=int(j)+1, left=float(x),
                       right=float(y), gap=float(gap), disjoint=gap > 0)


def validate_sequence(root):
    inputs = root.parent / ("BESLE-used.nml" if root.name == "modified-results" else "BESLE.nml")
    if huella(normalizar(inputs.read_bytes())) != P0_INPUT:
        raise ValueError(f"Unexpected two-rank P0 configuration at {inputs}")
    names = {f"Results_{k}.vtk" for k in range(1, 201)}
    if {p.name for p in root.glob("*.vtk")} != names:
        raise ValueError(f"Expected exactly 200 P0 outputs in {root}")


def p0(left, right):
    for root in (left, right):
        validate_sequence(root)
    steps, details = [], []
    for step in range(1, 201):
        name = f"Results_{step}.vtk"
        a, b = [vtk((root/name).read_bytes(), 1440, name) for root in (left, right)]
        report = comparar(a, b)
        rows = list(location_gaps(a, b))
        if len(rows) != report["excesos"]:
            raise ValueError(f"Comparator count mismatch at step {step}")
        details.extend(dict(step=step, **r) for r in rows)
        steps.append(dict(step=step, passed=report["pasa"], relative_l2=report["L2"],
                          violations=len(rows), disjoint=sum(r["disjoint"] for r in rows)))
    return dict(passed=all(r["passed"] for r in steps), steps_passed=sum(r["passed"] for r in steps),
                violations=len(details), disjoint=sum(r["disjoint"] for r in details),
                steps=steps, locations=details)


def p2(raw):
    """Bound the mean for candidates satisfying each reference ux tolerance.

    Freeze the 144 reference rows on the original face. This bound allows the
    entries to vary independently, ignoring all other fields and L2 constraints.
    """
    report = sample(raw)
    _, fields, _ = read_fields(raw)
    values = [Fraction(d[0]) for p, d in zip(fields["POINTS"], fields["Disp"])
              if vertex(a-b for a, b in zip(p, d))[0] == .01]
    n = len(values)
    if n != 144 or n != report["face_rows"]:
        raise ValueError("P2 face mismatch")
    mean = sum(values) / n
    width = sum(map(radius, values)) / n
    criteria = report["historical_mean"]
    target, limit = Fraction(criteria["target_m"]), Fraction(criteria["limit"])
    gap = abs(mean - target) - width - target * limit
    return dict(passed=criteria["status"] == "passed",
                sha256=report["sha256"], rows=n, reference_mean_um=report["sample_um"],
                allowed_mean_um=[float((mean + s*width)*10**6) for s in (-1, 1)],
                guide_um=[float(target*(1 + s*limit)*10**6) for s in (-1, 1)],
                gap_um=float(gap*10**6), disjoint=gap > 0)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="case", required=True)
    series = sub.add_parser("p0", help="Two 200-step results folders with adjacent namelists")
    series.add_argument("left", type=Path)
    series.add_argument("right", type=Path)
    sub.add_parser("p2", help="Fixed 10 mm cube VTK").add_argument("file", type=Path)
    args = parser.parse_args()
    result = p0(args.left, args.right) if args.case == "p0" else p2(args.file.read_bytes())
    print(json.dumps(dict(case=args.case, tolerances=TOLERANCE, **result), indent=2, allow_nan=False))
    return int(not result["passed"])


if __name__ == "__main__":
    raise SystemExit(main())
