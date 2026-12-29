"""Enclose exact P0 stresses for independent changes to recorded local inputs.

The box comes from two builds on two Windows hosts. It does not assert that
the unrecorded original inputs or any other machine lie in that box.
"""
from argparse import ArgumentParser
from contextlib import ExitStack
from fractions import Fraction as Q
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from acceptance import TOLERANCE
from audit_e945c4c.lectura import exigir, fichero, huella, salida, tabla, vtk
from p0_dispatch_check import NAMES, package
from p0_inverse_check import TENSOR, as_q, tangential_solution, tolerance
from p0_precision import geometry, solve
from p0_series_check import ARCHIVES, STEPS, WIDTH, read_series
from replay_109 import pins


def envelope(arrays):
    """Round nothing after reading the binary64 data. Center on the first run."""
    x = arrays[0]
    return x, np.maximum(x - np.minimum.reduce(arrays), np.maximum.reduce(arrays) - x)


def enclose(operators, loads, scales):
    """Bound each solution of (A+dA)(X+dX) = B+dB over the enclosing box."""
    a, da = envelope([as_q(m) for m in operators])
    b, db = envelope([as_q(m) for m in loads])
    n = len(a)
    inv = np.array(solve(operators[0], np.eye(n)), dtype=object)
    x = inv @ b
    exigir(np.array_equal(a @ x, b), "inexact central solution")
    k = abs(inv) @ da
    h = abs(inv) @ (db + da @ abs(x))
    # z = |dX| <= h + k z. A positive vector s with k s <= q s and
    # q < 1 guarantees nonsingularity of every matrix and bounds z.
    s = np.array([Q(v) for v in scales], dtype=object)
    exigir(s.shape == (n,) and min(s) > 0, "invalid scale")
    ks = k @ s
    q = max(ks / s)
    exigir(q < 1, "matrix box is not contractive")
    upper = h + np.outer(ks, np.max(h / s[:, None], axis=0) / (1-q))
    exigir(np.all(h + k @ upper <= upper), "invalid enclosure")
    return x, upper, q


def read_block(raw, mode):
    a = np.frombuffer(raw, "<f8")
    exigir(np.isfinite(a).all(), "nonfinite P0 trace")
    block = a[9:].reshape(480, WIDTH[mode])
    # Only the historical recorder inserts a 15x15 inverse between A and B.
    return (a[:9].reshape(3, 3), block[:, :225].reshape(480, 15, 15).transpose(0, 2, 1),
            block[:, -90:-45].reshape(480, 3, 15).transpose(0, 2, 1),
            block[:, -45:].reshape(480, 3, 15).transpose(0, 2, 1))


def projected(blocks, rows, component):
    """Propagate the local enclosure through interpolation and regional averaging."""
    w, dw = envelope([as_q(block[0]) for block in blocks])
    center = radius = qmax = Q(0)
    exact = np.zeros(len(blocks), dtype=object)
    logged = np.zeros(len(blocks), dtype=object)
    for row in rows:
        e, node = divmod(int(row), 3)
        operators = [m[e] for _, m, _, _ in blocks]
        loads = [b[e] for _, _, b, _ in blocks]
        x, dx, q = enclose(operators, loads, [200000000000]*6 + [1]*9)
        qmax = max(qmax, q)
        u, du = x[component], dx[component]
        center += w[node] @ u
        radius += abs(w[node]) @ du + dw[node] @ (abs(u) + du)
        for i, (weights, m, b, recorded) in enumerate(blocks):
            # A second derivation checks the exact solution for each observed
            # input separately, including all local components and load columns.
            local = tangential_solution(m[e], b[e])
            exigir(np.all(abs(local - x[:6]) <= dx[:6]), "missed local solution")
            weight = as_q(weights)[node]
            exact[i] += weight @ local[component]
            logged[i] += weight @ as_q(recorded[e][:6])[component]
    scale = Q(1, len(rows)*1000000)
    exigir(exact[0] == center and np.all(abs(exact-center) <= radius), "projection mismatch")
    return center*scale, radius*scale, qmax, exact*scale, logged*scale


def signed_gap(x, radius_x, y, radius_y):
    """A zero separation represents contact, including at an exact endpoint."""
    return abs(x-y) - radius_x - radius_y


def assess(a, b, c, r):
    """Compare a projected interval to both outputs at the same archived radius."""
    # Give the archive one additional ulp to cover a rounded subtraction.
    # Use the original, unexpanded radius for the candidate margin.
    limit = Q(float(tolerance(float(a))))
    gap = signed_gap(a, Q(float(np.nextafter(float(limit), np.inf))), c, r)
    room = limit - abs(b-c) - r
    return dict(reference_MPa=float(a), candidate_MPa=float(b), limit_MPa=float(limit),
                center_MPa=float(c), radius_MPa=float(r), reference_gap_MPa=float(gap),
                candidate_margin_MPa=float(room), disjoint=gap > 0, candidate_covers_box=room >= 0)


def study_step(step, old, new, traces, runs, xyz, ids, groups):
    name = NAMES[step-1]
    left, right = (f["Sigma_ij"] for f in (old, new))
    mask = abs(right-left) > tolerance(left)
    blocks, traced = [], []
    for host, mode in runs:
        raw = traces[host][mode][step]
        blocks.append(read_block(raw, mode))
        z, prefix, hashes = runs[host, mode]
        data = z.read(prefix+name)
        exigir(huella(data) == hashes[name], "trace VTK identity")
        fields = vtk(data, 1440, name)
        exigir(abs(fields["POINTS"]-fields["Disp"]-xyz).max() < 1.e-15, "trace mesh")
        traced.append(fields["Sigma_ij"])
    result = []
    for vertex, j in sorted({(int(ids[i]), int(j)) for i, j in zip(*np.where(mask))}):
        rows = groups[vertex]
        i = int(rows[0])
        exigir(all(np.all(f[rows, j] == f[i, j]) for f in (left, right, *traced)),
               "unexpected regional variation")
        c, r, q, exact, logged = projected(blocks, rows, j)
        error = max(abs(v-Q(float(f[i, j]))) for v, f in zip(logged, traced))
        exigir(error < Q(1, 10**10), "trace and projected VTK disagree")
        a, b = [Q(float(f[i, j])) for f in (left, right)]
        result.append(dict(step=step, region=i//144+1, vertex=vertex+1, component=j+1,
                           tensor=TENSOR[j], rows=[int(k)+1 for k in rows], count=len(rows),
                           **assess(a, b, c, r), max_contraction=float(q),
                           max_export_delta_MPa=float(error),
                           **{f"exact_{h}_{m}_MPa":float(x) for (h, m), x in zip(runs, exact)}))
    exigir(sum(row["count"] for row in result) == int(mask.sum()), "P0 multiplicity")
    return result


def run(data, output):
    spec = pins()
    hosts, traces, runs, results, inventory = {}, {}, {}, [], {}
    xyz, ids, groups = geometry()
    with ExitStack() as stack:
        def checked(path, expected):
            digest = fichero(path)
            exigir(digest == expected, path.name)
            inventory[path.name] = digest
            z = stack.enter_context(ZipFile(path))
            exigir(len(set(z.namelist())) == len(z.namelist()), "duplicate ZIP paths")
            return z

        inputs = []
        for key in ("archive", "candidate"):
            item = spec[key]
            z = checked(data/item["name"], item["sha256"])
            _, source, config = package(z, key == "archive")
            inputs.append((source, config))
        exigir(inputs[0][1] == inputs[1][1], "P0 input changed")
        for host, digest in ARCHIVES.items():
            path, = data.glob("*-stress-series-"+host+".zip")
            sources = {}
            metadata, traces[host] = read_series(checked(path, digest), config, sources)
            hosts[host] = {k:metadata[k] for k in ("cpu", "kernel", "commit", "history")}
            for mode in ("history", "standard"):
                runs[host, mode] = sources[mode+"-trace"]
        for step in STEPS:
            print("Checking recorded inputs at step", step, flush=True)
            name = NAMES[step-1]
            fields = [vtk(z.read(path+name), 1440, name) for (z, path, _), _ in inputs]
            for f in fields:
                exigir(abs(f["POINTS"]-f["Disp"]-xyz).max() < 1.e-15, "package mesh")
            results.extend(study_step(step, *fields, traces, runs, xyz, ids, groups))
    exigir({row["step"] for row in results} == set(STEPS), "trace coverage")
    counts = {key:sum(r["count"] for r in results if r[key])
              for key in ("disjoint", "candidate_covers_box")}
    summary = dict(scope="Local systems within the recorded input box only",
                   tolerances=TOLERANCE, archives=inventory, hosts=hosts, steps=STEPS,
                   sites=len(results), entries=sum(r["count"] for r in results), **counts)
    output.mkdir(parents=True, exist_ok=False)
    salida(output/"sites.json", results)
    tabla(output/"sites.csv", results)
    salida(output/"summary.json", summary)
    print("Out-of-limit entries", summary["entries"], counts)
    # The diagnostic is complete. The pinned comparisons still have failures.
    return 1


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path)
    parser.add_argument("output", type=Path)
    raise SystemExit(run(**vars(parser.parse_args())))
