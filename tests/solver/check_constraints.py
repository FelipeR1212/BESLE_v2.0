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
    # Only POINTS and Disp on the old clamped boundary can differ. Keep both
    # original files intact. Check all other tokens including the six stresses,
    # strains, topology and the displacements of every unconstrained vertex.
    a, b = [p.read_text().split() for p in (before, after)]
    x, old = fields(a)
    y, new = fields(b)
    changed = 0
    for i, p in enumerate(x):
        if abs(p[0]) > 1e-12:
            continue
        if any(new[i]) or any(abs(r - s) > 1e-15 for r, s in zip(p, y[i])):
            raise ValueError(f"Incorrect position or displacement on the clamp at {i}")
        if any(old[i]):
            changed += 1
        for start in (a.index("POINTS") + 3, a.index("Disp") + 4):
            first = start + 3 * i
            a[first:first+3] = b[first:first+3]
    if a != b or not changed:
        raise ValueError("Static output changed outside the clamp or missed the original defect")
    print(f"PASS: static control, {changed} clamped samples corrected, all other tokens unchanged")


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
