"""Regression tests for displacements projected onto shared VTK vertices."""
import math
from pathlib import Path
import sys

from check_static import field


def fields(tokens):
    x = field(tokens, "POINTS", 3)
    u = field(tokens, "Disp", 3)
    if len(x) != len(u):
        raise ValueError("Inconsistent displacement count")
    return [[a - b for a, b in zip(p, d)] for p, d in zip(x, u)], u


def static_control(before, after):
    # Check all original tokens. Only the clamp may change physically. Allow
    # at most 1e-18 m of rounding in free displacements and their coordinates,
    # far below the 1e-9 absolute limit in the cross-platform comparison.
    a, b = [p.read_text().split() for p in (before, after)]
    x, old = fields(a)
    y, new = fields(b)
    if len(x) != len(y):
        raise ValueError("Changed VTK point count")
    changed = 0
    worst = 0.
    for i, p in enumerate(x):
        if abs(p[0]) <= 1e-12:
            if any(new[i]) or any(abs(r - s) > 1e-15 for r, s in zip(p, y[i])):
                raise ValueError(f"Incorrect position or displacement on the clamp at {i}")
            if any(old[i]):
                changed += 1
        for start in (a.index("POINTS") + 3, a.index("Disp") + 4):
            first = start + 3 * i
            if abs(p[0]) > 1e-12:
                worst = max(worst, *(abs(float(a[k]) - float(b[k])) for k in range(first, first + 3)))
            a[first:first+3] = b[first:first+3]
    if a != b or not changed or worst > 1.e-18:
        raise ValueError(f"Static control failed, corrected {changed}, free maximum {worst} m")
    print(f"PASS: static control, {changed} corrected, free maximum {worst} m, all other tokens unchanged")


def check(root):
    def vtk(case, name="Results"):
        return (root / case / "Results" / (name + ".vtk")).read_text().split()

    # The title on line two is the only difference allowed between these files.
    faces = vtk("P2A")
    groups = vtk("groups1", "Results_2")
    if faces[:5] + faces[6:] != groups[:5] + groups[6:]:
        raise ValueError("Face and group solutions differ at full load")

    for case in ("static", "legacy", "transient", "half", "P1A", "P1B", "P2A", "P2B",
                 "shear", "groups1", "groups2"):
        for file in (root / case / "Results").glob("*.vtk"):
            x, u = fields(file.read_text().split())
            # (coordinate, plane, component, imposed value)
            constraints = [(0, 0, k, 0) for k in range(3)]
            if case.startswith("P1"):
                constraints = [(k, 0, k, 0) for k in range(3)]
                if case == "P1B":
                    constraints.append((2, .01, 2, 0))
            if case == "shear":
                constraints = [(1, 0, 0, 0), (1, 0, 1, 0), (1, 1, 0, .001),
                               (1, 1, 1, 0), (2, 0, 2, 0)]
            for axis, plane, comp, target in constraints:
                selected = [v[comp] for p, v in zip(x, u) if abs(p[axis] - plane) < 1e-10]
                if not selected or not all(math.isclose(v, target, rel_tol=1e-14) for v in selected):
                    raise ValueError(f"{file} violated component {comp} on axis {axis} at {plane}")
    print("PASS: prescribed displacements and full P2 face/group equivalence")


if __name__ == "__main__":
    if len(sys.argv) == 3:
        static_control(Path(sys.argv[1]), Path(sys.argv[2]))
    else:
        check(Path(sys.argv[1]))
