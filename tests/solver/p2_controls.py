"""Paired tests on the unchanged P2 material, load, mesh geometry and supports.

Only the local order of the triangles varies in the static series. The
one-step transient series varies density and time step in an independent
build of rc1. Its values are a sensitivity test, not a historical claim.
"""
from collections import Counter
from hashlib import sha256
from itertools import product
import json
import math
from pathlib import Path
import re
from shutil import copyfile
import sys

from acceptance import TOLERANCE
from group_cases import cube
from p2_sampling import FIELDS, FIXTURE, read_fields, sample, vertex

STATIC = ("P2A", "P2B")
ORDERS = ("reverse", "alternating", "outward")
GRID = tuple(product((15, 12, 9), (9, 6, 3)))
INFO = "Static recovery: full normal orientation"
MESH = Path("Mesh/Custom/Model.dat")
MATERIAL = Path("Material/Data/Isotropic/Iso_nu03.dat")
VTK = Path("Results/Results.vtk")
BASE = FIXTURE.parent


def switch(points, cell, normal, index, mode):
    if mode == "reverse":
        return True
    if mode == "alternating":
        return index % 2 == 0
    if mode != "outward":
        raise ValueError("Unknown ordering")
    p, q, r = [points[j-1] for j in cell]
    a, b = [[x-y for x, y in zip(w, p)] for w in (q, r)]
    dot = sum(normal[i]*(a[j]*b[k]-a[k]*b[j]) for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)))
    if abs(dot) < 1.e-12:
        raise ValueError("Degenerate P2 element or incompatible normal")
    return dot < 0.


def reorder(path, mode):
    points, cells, directions = cube(path)
    lines = path.read_text().splitlines()
    for i, (tri, normal) in enumerate(zip(cells, directions)):
        if switch(points, tri, normal, i, mode):
            a, b, c = tri
            lines[3+len(points)+i] = f"{b:10d}{a:10d}{c:10d}"
    path.write_text("\n".join(lines)+"\n")


def cases():
    for name, mode in product(STATIC, ORDERS):
        yield f"{name}-{mode}", (BASE/(name+".nml")).read_text(), mode
    for rho, dt in GRID:
        cfg = (BASE/"P2B.nml").read_text().replace(
            "transient = 0", f"transient = 1, time_steps = 1, dt = 1.d-{dt}, density = 1.d-{rho}")
        yield f"t-{rho}-{dt}", cfg, None


def prepare(root):
    root.mkdir(parents=True)
    for name, cfg, mode in cases():
        path = root/name
        for sub in ("OOC", "Results", MESH.parent, MATERIAL.parent):
            (path/sub).mkdir(parents=True)
        for dest in (MESH, MATERIAL):
            copyfile(BASE/dest.name, path/dest)
        if mode:
            reorder(path/MESH, mode)
        (path/"BESLE.nml").write_text(cfg)


def pair(a, b):
    """Match by element and undeformed local vertex. Never rewrite a VTK."""
    def indexed(raw):
        _, fields, cells = read_fields(raw)
        x, u = fields["POINTS"], fields["Disp"]
        coords = [vertex(v-w for v, w in zip(p, d)) for p, d in zip(x, u)]
        rows = {}
        for k, cell in enumerate(cells):
            for i in cell:
                key = (k, coords[i])
                if key in rows:
                    raise ValueError("Repeated vertex on one triangle")
                rows[key] = {f: fields[f][i] for f in FIELDS}
        return rows

    left, right = indexed(a), indexed(b)
    if left.keys() != right.keys():
        raise ValueError("Different element geometry")
    diffs, ref = [], []
    excess = Counter()
    for key in left:
        for field in FIELDS:
            for x, y in zip(left[key][field], right[key][field]):
                delta = abs(y-x)
                diffs.append(delta*delta)
                ref.append(x*x)
                excess[field] += int(delta > TOLERANCE["atol"] + TOLERANCE["rtol"]*abs(x))
    l2 = math.sqrt(math.fsum(diffs)/math.fsum(ref))
    return dict(components=len(ref), violations=dict(excess), relative_L2=l2,
                passed=not any(excess.values()) and l2 <= TOLERANCE["max_relative_l2"])


def inspect(path, static):
    log = (path/"BESLE.log").read_text(errors="replace")
    if ("TOTAL PROCESSING TIME" not in log or "MUMPS ERROR" in log or
            re.findall(r"STEP :\s*(\d+)", log) != ["1"] or
            (INFO in log) != static or "mean-Z datum" in log or
            sorted((path/"Results").glob("*.vtk")) != [path/VTK]):
        raise ValueError(f"Incomplete run or unexpected recovery in {path.name}")
    raw = (path/VTK).read_bytes()
    obs = sample(raw)
    if static and obs["area"]["status"] != "passed":
        raise ValueError("Static area/clamp check failed")
    return raw, obs


def check(root):
    lab = root/"p2-controls"
    baselines = {case: inspect(root/case, True)[0] for case in STATIC}
    results = {}
    failures = []
    for name, cfg, mode in cases():
        folder = lab/name
        if (folder/"BESLE.nml").read_text() != cfg or (folder/MATERIAL).read_text() != (BASE/MATERIAL.name).read_text():
            raise ValueError("Unexpected P2 configuration or material")
        raw, obs = inspect(folder, bool(mode))
        p, c, n = cube(folder/MESH)
        pp, cc, nn = cube(FIXTURE)
        expected = [(t[1], t[0], t[2]) if mode and switch(pp, t, v, j, mode) else t
                    for j, (t, v) in enumerate(zip(cc, nn))]
        if (p, c, n) != (pp, expected, nn):
            raise ValueError("Unexpected control mesh")
        row = dict(observation=obs, mesh_sha256=sha256((folder/MESH).read_bytes()).hexdigest())
        if mode:
            source = name.split("-")[0]
            row["comparison"] = pair(baselines[source], raw)
            if not row["comparison"]["passed"]:
                failures.append(name)
        else:
            _, rho, dt = name.split("-")
            row.update(density_kg_m3=10.**(-int(rho)), dt_s=10.**(-int(dt)))
        results[name] = row
    (lab/"measurements.json").write_text(json.dumps(results, indent=2, allow_nan=False)+"\n")
    if failures:
        raise ValueError("Winding changed physical fields: " + ", ".join(failures))
    print("PASS: six full-field P2 winding pairs. Recorded nine transient controls.")


if __name__ == "__main__":
    command, destination = sys.argv[1:]
    {"prepare": prepare, "check": check}[command](Path(destination))
