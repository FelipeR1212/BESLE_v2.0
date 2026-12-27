"""Replay local P0 stresses from recorded systems and inspect P3 mesh winding.

Usage: python tests/solver/normal_replay.py P0.zip candidate.zip new-output
Inputs are the original P0 and main a2e9bb2 evidence volumes. There is no
new global solve. Only the three rows imposing traction are replaced.
"""
from argparse import ArgumentParser
from io import BytesIO, StringIO
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from audit_e945c4c.lectura import exigir, fichero, huella, normalizar, salida, tabla
from p0_precision import MESH, ROOT, check_probe, geometry

P0 = {"windows": "probe/17347857791-recovery-windows.zip",
      "linux": "probe/17348036884-recovery-linux.zip"}
P3 = {"windows": ("data/17882394746-general-windows.zip", ""),
      "linux": ("data/17881663505-solver-linux.zip", "P3/")}


def winding(raw, count):
    f = StringIO(raw.decode("ascii"))
    regions = int(next(f))

    def rows():
        size, width = map(int, next(f).split())
        a = np.array([next(f).split() for _ in range(size)], dtype=float)
        exigir(a.shape == (size, 3) and width == 3 and np.isfinite(a).all(), "mesh layout")
        return a

    nodes, cells, normals = rows(), rows(), rows()
    exigir(len(cells) == len(normals) == count and (cells == cells.astype(int)).all() and
           cells.min() >= 1 and cells.max() <= len(nodes), "connectivity")
    tri = nodes[cells.astype(int)-1]
    cross = np.cross(tri[:, 0]-tri[:, 2], tri[:, 1]-tri[:, 2])
    proj = (cross*normals).sum(axis=1)
    exigir(np.all(abs(proj) > 0), "ambiguous initial orientation")
    opposite = proj < 0
    return normals, dict(regions=regions, elements=count, reversed=int(opposite.sum()),
                         reversed_with_zero=int((opposite & (normals == 0).any(axis=1)).sum()),
                         mesh_sha256_lf=huella(normalizar(raw)))


def local_stress(a, rhs, interpolation, ids):
    a = a.copy()
    modulus = abs(a[0, :6, 6:]).max()
    a[:, :, :6] *= modulus
    size = abs(a).max(2)[:, :, None]
    x = np.linalg.solve(a/size, rhs/size)
    stress = (interpolation @ (x[:, :6].transpose(0, 2, 1)*modulus)).reshape(-1, 6)
    sums = np.zeros((ids.max()+1, 6))
    np.add.at(sums, ids, stress)
    return (sums/np.bincount(ids)[:, None])[ids]/1.e6


def replace_normals(a, ref):
    # Two derivatives of deformed position in the element equations.
    s, t = [a[:, k, [6, 13, 11]] for k in (9, 12)]
    cross = np.cross(s, t)
    unit = cross/np.linalg.norm(cross, axis=1)[:, None]
    old = a[:, 6, [0, 5, 4]]
    reverse = (unit*ref).sum(axis=1) < 0
    legacy = np.where(reverse[:, None] & (ref != 0), -unit, unit)
    error = float(abs(legacy-old).max())
    exigir(error < 1.e-11, ("legacy geometry mismatch", error))
    # Keep the recorded precision on unchanged entries.
    fixed = np.where(reverse[:, None] & (ref == 0), -old, old)
    exigir(abs(fixed - np.where(reverse[:, None], -unit, unit)).max() < 1.e-11, "new normal")
    for i, cols in enumerate(([0, 5, 4], [5, 1, 3], [4, 3, 2]), 6):
        exigir((a[:, i, cols] == old).all(), "traction rows")
        a[:, i, cols] = fixed

    def defect(n):
        return max(float((abs((edge*n).sum(1))/np.linalg.norm(edge, axis=1)).max())
                   for edge in (s, t))

    return dict(reversed=int(reverse.sum()), old_error=error,
                old_nonorthogonality=defect(old), new_nonorthogonality=defect(fixed))


def replay(z, exact, normals, ids, platform):
    check_probe(z)
    a = np.empty((480, 15, 15))
    rhs = np.zeros((480, 15, 3))
    raw = np.frombuffer(z.read("balanced-fixed/recovery.bin"), "<f8")
    exigir(len(raw) == 99+200*480*252 and np.isfinite(raw).all(), "probe stream")
    a[:, :6] = raw[:90].reshape(6, 15, order="F")
    interpolation = raw[90:99].reshape(3, 3)
    steps = []
    corrected = np.empty_like(exact)
    for k, block in enumerate(raw[99:].reshape(200, 480, 252)):
        a[:, 6:] = block[:, :135].reshape(-1, 15, 9).transpose(0, 2, 1)
        rhs[:, 6:] = block[:, 135:162].reshape(-1, 3, 9).transpose(0, 2, 1)
        baseline = local_stress(a, rhs, interpolation, ids)
        limit = 1.e-9+1.e-6*abs(exact[k])
        replay_error = abs(baseline-exact[k])
        exigir((replay_error <= limit).all(), (platform, k+1, "legacy replay"))
        info = replace_normals(a, normals)
        corrected[k] = local_stress(a, rhs, interpolation, ids)
        delta = abs(corrected[k]-baseline)
        steps.append(dict(system=platform, step=k+1, replay_max_MPa=float(replay_error.max()),
                          max_change_MPa=float(delta.max()), above_previous_tolerance=int((delta > limit).sum()),
                          **info))
    exigir(np.isfinite(corrected).all(), "corrected field")
    return corrected, steps


def run(p0, main, out):
    out.mkdir(parents=True)
    _, ids, _ = geometry()
    normals, initial = winding((ROOT/MESH).read_bytes(), 480)
    summary = dict(P0=dict(mesh=initial, sha256=fichero(p0), scope="local replay only"),
                   P3=dict(sha256=fichero(main), scope="initial mesh only"))
    rows, corrected = [], {}
    with ZipFile(p0) as archive:
        for system, path in P0.items():
            name = "record/precision/"+system+"/exact_MPa.npy"
            exact = np.load(BytesIO(archive.read(name)), allow_pickle=False)
            exigir(exact.shape == (200, 1440, 6) and np.isfinite(exact).all(), name)
            with ZipFile(BytesIO(archive.read(path))) as z:
                corrected[system], steps = replay(z, exact, normals, ids, system)
            rows.extend(steps)
            summary["P0"][system] = dict(
                changed_steps=sum(r["above_previous_tolerance"] > 0 for r in steps),
                above_previous_tolerance=sum(r["above_previous_tolerance"] for r in steps),
                **{name: max(r[name] for r in steps) for name in
                   ("replay_max_MPa", "max_change_MPa", "old_nonorthogonality", "new_nonorthogonality")})
    x = corrected["linux"]
    d = abs(corrected["windows"]-x)
    summary["P0"]["replayed_stress_comparison"] = dict(
        values=int(x.size), above_tolerance=int((d > 1.e-9+1.e-6*abs(x)).sum()),
        max_MPa=float(d.max()), relative_L2=float(np.linalg.norm(d)/np.linalg.norm(x)))
    tabla(out/"local_P0.csv", rows)
    with ZipFile(main) as archive:
        for system, (path, prefix) in P3.items():
            with ZipFile(BytesIO(archive.read(path))) as z:
                raw = z.read(prefix+"Mesh/General/Meshes/DAT/Input_data.dat")
                _, info = winding(raw, 8640)
                summary["P3"][system] = info
    exigir(summary["P3"]["linux"] == summary["P3"]["windows"], "P3 meshes differ")
    salida(out/"normal_replay.json", summary)
    print("Replayed P0 local systems for both platforms and checked P3 mesh identity.")
    return corrected


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    for key in ("p0", "main", "out"):
        p.add_argument(key, type=Path)
    run(**vars(p.parse_args()))
