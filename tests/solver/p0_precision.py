"""Independent stress reference for the two recorded P0 recovery probes.

Each 15x15 system and its three loads are the binary64 inputs saved by
recovery_probe.py. Use exact rational arithmetic through interpolation
and averaging. Round the result once to compare it to the VTK fields.
These are fixed-kernel traces, not the unavailable original run matrices.
"""
from argparse import ArgumentParser
from fractions import Fraction
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from audit_e945c4c.lectura import exigir, fichero, huella, normalizar, salida, tabla, vtk

ROOT = Path(__file__).resolve().parents[2] / "BESLE_ROOT"
MESH = "Mesh/Box/Transient.dat"
MATERIAL = "Material/Data/Isotropic/Material_9.dat"
CASES = ("strict-fixed", "balanced-fixed")


def rational(x):
    return Fraction.from_float(float(x)) if x else 0


def solve(a, b):
    """Exact forward elimination and back substitution with all RHS together."""
    n = len(a)
    rows = [[rational(x) for x in row] for row in np.column_stack((a, b))]
    original = [r[:] for r in rows]
    for k in range(n):
        pivot = next((i for i in range(k, n) if rows[i][k]), None)
        exigir(pivot is not None, ("singular recovery matrix", k))
        rows[k], rows[pivot] = rows[pivot], rows[k]
        p = rows[k]
        # Nonzero entries retain Fraction type, including integral values.
        for j in range(k+1, len(p)):
            if p[j]:
                p[j] /= p[k]
        for r in rows[k+1:]:
            if r[k]:
                for j in range(k+1, len(p)):
                    if p[j]:
                        r[j] -= r[k] * p[j]
    x = [r[n:] for r in rows]
    for k in reversed(range(n)):
        for j in range(k+1, n):
            if rows[k][j]:
                x[k] = [u - rows[k][j]*v for u, v in zip(x[k], x[j])]
    for row in original:
        for column, target in enumerate(row[n:]):
            exigir(sum(c * x[j][column] for j, c in enumerate(row[:n]) if c) == target,
                   "Nonzero exact residual")
    return x


def geometry():
    lines = (ROOT / MESH).read_text().splitlines()
    exigir(lines[0].split() == ["10"] and lines[1].split() == ["720", "3"] and
           lines[722].split() == ["480", "3"] and
           [int(s) for s in lines[-11:-1]] == [48]*10, "Unexpected P0 mesh")
    vertices = np.array([r.split() for r in lines[2:722]], float)
    triangles = np.array([r.split() for r in lines[723:1203]], int)-1
    exigir(np.all((0 <= triangles) & (triangles < len(vertices))), "Connectivity")
    xyz = vertices[triangles].reshape(1440, 3)
    # connectivity_plot averages coincident geometric nodes inside each region.
    keys = np.column_stack((np.arange(1440)//144, xyz))
    unique, ids = np.unique(keys, axis=0, return_inverse=True)
    groups = [np.flatnonzero(ids == k) for k in range(len(unique))]
    exigir(len(groups) == 260, "P0 region geometry")
    # scale_size_1 is stored with these digits in the pinned P0 namelist.
    return xyz * 1.0000000474974513e-3, ids.ravel(), groups


def exact_step(h, interpolation, block, groups):
    # Stream layout is documented by the WRITE statements in recovery_probe.py.
    # Each 3x3 set of interpolation weights is stored as a 9x1 vector.
    weights = [[rational(w) for w in r] for r in interpolation]
    nodal = []
    for raw in block:
        a = np.vstack((h, raw[:135].reshape(9, 15, order="F")))
        b = np.vstack((np.zeros((6, 3)), raw[135:162].reshape(9, 3, order="F")))
        x = solve(a, b)[:6]
        for w in weights:
            nodal.append([sum(s*t for s, t in zip(row, w)) for row in x])
    result = np.empty((1440, 6))
    for rows in groups:
        result[rows] = [float(sum(nodal[j][c] for j in rows) / (len(rows)*1000000))
                        for c in range(6)]
    return result


def project(values, interpolation, groups):
    stress = values.reshape(480, 3, 15)[:, :, :6]
    result = (interpolation @ stress).reshape(1440, 6)
    for rows in groups:
        result[rows] = result[rows].mean(axis=0)
    return result / 1.e6


def check_probe(z):
    manifest = json.loads(z.read("report.json"))
    checksums = {}
    for label in CASES:
        info = manifest[label]
        exigir(info["completed"] and info["ranks"] == info["rank_traces"] == 2 and
               info["kernels"] == ["Sandybridge"] and len(info["vtk"]) == 200, label)
        for p in (MESH, MATERIAL):
            exigir(normalizar(z.read(label+"/"+p)) == normalizar((ROOT / p).read_bytes()), p)
        hashes = {v["name"]: v["sha256"] for v in info["vtk"]}
        files = [f"{label}/Results/Results_{i}.vtk" for i in range(1, 201)]
        exigir(sorted(files) == sorted(p for p in z.namelist()
                                       if p.startswith(label+"/Results/") and p.endswith(".vtk")), label)
        checksums[label] = hashes
    inputs = {huella(normalizar(z.read(label+"/BESLE.nml"))) for label in CASES}
    exigir(inputs == {"899db7e15bfb1e33dcb24d37ece0f43dd3e16f24773d9567f4cb99b97b924dcf"},
           "Unexpected P0 configuration")
    return checksums


def evaluate(path, out):
    out.mkdir(parents=True, exist_ok=True)
    xyz, ids, groups = geometry()
    stats = []
    reference = np.empty((200, 1440, 6), dtype="<f8")
    with ZipFile(path) as z:
        hashes = check_probe(z)
        host = json.loads(z.read("host.json"))
        raw = z.read("balanced-fixed/recovery.bin")
        v = np.frombuffer(raw, "<f8")
        exigir(len(v) == 99+200*480*252 and np.isfinite(v).all(), "Invalid trace")
        h = v[:90].reshape(6, 15, order="F")
        n = v[90:99].reshape(3, 3)
        blocks = v[99:].reshape(200, 480, 252)
        for i, block in enumerate(blocks, 1):
            exact = exact_step(h, n, block, groups)
            reference[i-1] = exact
            limit = 1.e-9 + 1.e-6*abs(exact)
            name = f"Results_{i}.vtk"
            for key, start in zip(CASES, (162, 207)):
                data = vtk(z.read(f"{key}/Results/{name}"), 1440, name, {"sha256": hashes[key][name]})
                exigir(np.allclose(xyz, data["POINTS"]-data["Disp"], rtol=0, atol=1.e-15), "Row order")
                observed = data["Sigma_ij"]
                replay = project(block[:, start:start+45], n, groups)
                diff = abs(replay-observed)
                exigir(diff.max() < 1.e-11, (i, key, "Trace disagrees with printed stresses"))
                err = abs(observed-exact)
                row, col = np.unravel_index(err.argmax(), err.shape)
                bad = err > limit
                unique = {(int(ids[j]), int(c)) for j, c in zip(*np.where(bad))}
                stats.append(dict(step=i, trial=key, fields=err.size, max_replay_MPa=diff.max(),
                                  max_abs_MPa=err.max(), max_row=int(row)+1, component=int(col)+1,
                                  max_ratio=(err/limit).max(), over=int(bad.sum()), sites=len(unique)))
            if i % 20 == 0:
                print(path.name, i, flush=True)
    np.save(out/"exact_MPa.npy", reference, allow_pickle=False)
    tabla(out/"errors.csv", stats)
    summary = dict(trace_sha256=huella(raw), archive_sha256=fichero(path), host=host,
                   output_sha256=fichero(out/"exact_MPa.npy"), systems=200*480, rhs=200*480*3,
                   stress_values_per_trial=reference.size, trials={})
    for key in CASES:
        rows = [r for r in stats if r["trial"] == key]
        summary["trials"][key] = dict(max_abs_MPa=max(r["max_abs_MPa"] for r in rows),
                                     max_replay_MPa=max(r["max_replay_MPa"] for r in rows),
                                     over=sum(r["over"] for r in rows), sites=sum(r["sites"] for r in rows),
                                     steps_over=sum(r["over"] > 0 for r in rows))
    salida(out/"trace.json", summary)
    print(summary["trials"], flush=True)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("trace", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    evaluate(args.trace, args.output)
