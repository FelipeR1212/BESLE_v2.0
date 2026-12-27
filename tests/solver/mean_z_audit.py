"""Audit three fixed mean-Z trials, including historical and negative controls.

Usage: python tests/solver/mean_z_audit.py trial-data shear-data new-output
Both input directories contain the unmodified Actions ZIPs (prefix each
filename with its artifact ID). This does not change product acceptance.
"""
from argparse import ArgumentParser
from itertools import combinations
import json
from pathlib import Path
import re
from zipfile import ZipFile

import numpy as np

from audit_e945c4c.lectura import comparar, exigir, fichero, huella, normalizar, salida, tabla, vtk
from mean_z_trial import REJECT, RANKS
from p2_face import AREA_REFERENCE_M, P2_LIMIT
from shear_audit import ARTIFACT, L, NORMALS, ROOT, interpolate, mesh, vectors

SYSTEMS = ("linux", "windows")
COMMITS = {"mesh": "fc8bb4fa8e659a3aaf85cc7a22134c716f24305d",
           "before": "d6c7ca2536ad2264baecac5dad987ae1aa7a7680",
           "after": "c6cfa07ada7c02a3505a70bc51ba9d602d67be0b"}
HASHES = {
    "mesh": {"linux": "086f0f9e88086701143be7369545aaeb37699c9f28fb94f4c12f3d8a9c87cab2",
             "windows": "470f66b0c81f313822dfa30e30b4468d2ce186c00518773e2687189b8a4c98a2"},
    "before": {"linux": "91433869b19deea224dc6325b9a5b84dc92bb4f54a7fdb0b223cf50c7b586149",
               "windows": "b0e6fff29d29b82faceccc66b89dfb64e4d12560fb4f1156645eb90444587d6d"},
    "after": {"linux": "7486e4933ebe23b4c43cf558944343138351c4519175350a71629be0b02e8f0a",
              "windows": "2360540ac02480195446fefd83cee0c4c199f9637e51a4b89f31a8768cee4ea0"}}
SCALE = {"mean": 1., "negative": -1., "half": .5}
NPOINTS = {"fine_shear": 2304, "refined": 2304, "cavity_tension": 2256, "multireg_tension": 2700, "transient3": 1440}
MESH_TRIALS = ("reverse_P2", "reverse_shear", "mirror", "fine_shear")
DATUM = (*SCALE, "reverse_shear", "mirror", "fine_shear")
SINGLE = ("native", "tension", "half", "negative", "refined", *REJECT)
EXTRA = ("P1A", "P1B", "static_tension_disp", "static_noflags", "static_qs_nosteps",
         "inverted", "cavity_tension", "multireg_tension", "transient3")
GROUPS = ("mean", "roller", "P2A", "P2B")


def p2_config(z, tag, row):
    source = ROOT/"config"
    mat = normalizar(z.read(tag+"/Material/Data/Isotropic/Iso_nu03.dat"))
    exigir(mat == normalizar((source/"Iso_nu03.dat").read_bytes()), tag+" material")
    c = np.asarray([line.split() for line in mat.splitlines()[-6:]], float)
    mu = 200000/2.6
    expected = np.diag([2*mu]*3 + [mu]*3)
    expected[:3, :3] += 1.5*mu
    exigir(np.allclose(c, expected, rtol=1.e-14, atol=0), "P2 stiffness matrix")
    cfg = normalizar((source/(row["source"]+".nml")).read_bytes())
    cfg = cfg.replace(b"mpi_processes = 2", ("mpi_processes = "+str(row["ranks"])).encode())
    exigir(normalizar(z.read(tag+"/BESLE.nml")) == cfg, tag+" configuration")
    if not tag.startswith(("refined", "reverse_P2")):
        exigir(normalizar(z.read(tag+"/Mesh/Custom/Model.dat")) ==
               normalizar((source/"Model.dat").read_bytes()), tag+" mesh")


def p2_values(data):
    u = data["Disp"]
    x = data["POINTS"]-u
    face = abs(x[:, 0]-.01) < 1.e-10
    clamp = abs(x[:, 0]) < 1.e-10
    tri = x.reshape(-1, 3, 3)
    weights = .5*np.linalg.norm(np.cross(tri[:, 1]-tri[:, 0], tri[:, 2]-tri[:, 0]), axis=1)
    loaded = face.reshape(-1, 3).all(axis=1)
    expected = (32, 144, 25) if len(u) == 576 else (128, 480, 81)
    counts = (int(loaded.sum()), int(face.sum()), len(np.unique(x[face].round(12), axis=0)))
    exigir(counts == expected and clamp.sum() == counts[1] and not u[clamp].any() and
           abs(weights[loaded].sum()-1.e-4) < 1.e-16 and (weights > 0).all() and
           np.allclose(np.ptp(x, axis=0), .01, rtol=0, atol=1.e-14), "face, domain or clamp")
    mean = np.average(u[:, 0].reshape(-1, 3)[loaded].mean(axis=1), weights=weights[loaded])
    sample = u[face, 0].mean()
    peak = u[face, 0].max()
    internal = abs(mean/AREA_REFERENCE_M-1)
    historic = abs(sample/4.926e-6-1)
    return dict(triangles=counts[0], samples=counts[1], vertices=counts[2],
                area_um=float(mean*1.e6), sample_um=float(sample*1.e6), peak_um=float(peak*1.e6),
                area_error=float(internal), sample_error=float(historic),
                area_within_limit=bool(internal <= P2_LIMIT), sample_within_limit=bool(historic <= .005))


def shear_values(data, label, log):
    s, e = data["Sigma_ij"][:, 5].mean(), data["Epsilon_ij"][:, 5].mean()
    uz = data["Disp"][:, 2].mean()
    scale = SCALE.get(label, 1.)
    exigir(abs(s/(scale*210/2.6)-1) < .01 and abs(e/(scale*.0005)-1) < .01, "shear means")
    exigir((abs(uz) <= 1.e-5) == (label != "native"), "unresolved translation or missing control")
    values = []
    if label in DATUM:
        for name in ("relative RHS projection", "residual against original RHS", "residual against projected RHS"):
            matches = re.findall("Mean-Z "+name+r":\s+(\S+)", log)
            exigir(len(matches) == 1, name)
            values.append(float(matches[0]))
        exigir(0 <= values[0] <= 1.e-5 and abs(values[0]-values[1]) < 1.e-12 and
               0 <= values[2] <= 1.e-10, "projection diagnostics")
    return dict(mean_uz_m=float(uz), sigma12_MPa=float(s), epsilon12=float(e),
                removed=values[0] if values else None, original=values[1] if values else None,
                projected=values[2] if values else None)


def inspect(z, version, system, tables):
    host = json.loads(z.read("host.json"))
    runs = json.loads(z.read("runs.json"))
    exigir(host["commit"] == COMMITS[version] and host["system"].lower().startswith(system), "host")
    required = {f"{label}-n4" for label in SINGLE+GROUPS}
    groups = GROUPS if version != "before" else GROUPS[:2]
    required.update(f"{label}-n{n}" for label in groups for n in RANKS)
    if version != "before":
        required.update(k+"-n4" for k in EXTRA)
        exigir(b"PASS: tilted face, both windings" in z.read("probe/normal.log"), "orientation probe")
    if version == "mesh":
        required.update(k+"-n4" for k in MESH_TRIALS)
    exigir(set(runs) == required, "unexpected run list")
    results = {}
    for tag, row in sorted(runs.items()):
        key = dict(version=version, system=system, tag=tag)
        label, n = tag.split("-n")
        for kind in ("config", "log"):
            record = row[kind]
            exigir(huella(z.read(tag+"/"+record["name"])) == record["sha256"], (tag, kind))
        log = z.read(tag+"/BESLE.log").decode(errors="replace")
        outputs = {v["name"]: v for v in row["outputs"]}
        actual = [p.split("/")[-1] for p in z.namelist() if p.startswith(tag+"/Results/") and p.endswith(".vtk")]
        exigir(int(n) == row["ranks"] and sorted(outputs) == sorted(actual), tag)
        tables["runs"].append(dict(**key, status=row["status"], datum=row["datum"],
                                   files=len(actual), expected_rejection=label in REJECT))
        if label in REJECT:
            exigir(row["status"] != 0 and "BESLE DATUM ERROR: "+REJECT[label] in log and
                   not actual and "TOTAL PROCESSING TIME" not in log, tag+" rejection")
            continue
        names = ["Results.vtk"] if label != "transient3" else [f"Results_{i}.vtk" for i in range(1, 4)]
        exigir(row["status"] == 0 and sorted(actual) == names and "MUMPS ERROR" not in log and
               "TOTAL PROCESSING TIME" in log and "Core: Sandybridge" in log and
               ("mean-Z datum set before recovery" in log) == (label in DATUM) and
               row["datum"] == ("mean-z" if label in DATUM else None) and
               f"Active MPI processes: {n}" in z.read(tag+"/Results/run_parameters.txt").decode(),
               tag+" solver status")
        for name in names:
            data = vtk(z.read(tag+"/Results/"+name), NPOINTS.get(label, 576), name, outputs[name])
            results[tag, name] = data
        if label in (*DATUM, "native", "roller"):
            tables["shear"].append(dict(**key, **shear_values(data, label, log)))
        if label in ("P2A", "P2B", "refined", "reverse_P2"):
            p2_config(z, tag, row)
            tables["P2"].append(dict(**key, **p2_values(data)))
    if version == "mesh":
        symmetry_and_order(version, system, results, tables)
        values = {r["tag"]: r for r in tables["shear"]
                  if (r["system"], r["version"]) == (system, version)}
        coarse, fine = values["mean-n4"], values["fine_shear-n4"]
        exigir(fine["removed"] < coarse["removed"] and values["mirror-n4"]["removed"] < 1.e-12,
               system+" mesh projection check")
        for k, exact in (("sigma12_MPa", 210/2.6), ("epsilon12", .0005)):
            exigir(abs(fine[k]-exact) < abs(coarse[k]-exact), system+" refined "+k)
    return results


def recovery(ids, xyz, bc, d, t, modulus, legacy):
    """Independent isotropic reconstruction from two edge derivatives and traction.

    Write grad(u) = G0 + r tensor m where m is the geometric normal. G0
    matches the edge derivatives and has zero derivative along m. The three
    traction equations on the supplied normal n determine r. Only the old
    branch uses a traction normal that can differ from m.
    """
    mu = modulus/2.6
    lam = 1.5*mu
    u = d.reshape(-1, 3, 3)
    pos = L @ xyz.reshape(-1, 3, 3) + u
    a, b = pos[:, 0]-pos[:, 2], pos[:, 1]-pos[:, 2]
    n = np.cross(a, b)
    n /= np.linalg.norm(n, axis=1)[:, None]
    expected = NORMALS[bc[:, 0].astype(int)-1]
    flip = (expected*n).sum(1) < 0
    m = n.copy()
    m[flip] *= -1
    if legacy:
        n[flip[:, None] & (expected != 0)] *= -1
    else:
        n = m
    mat = np.stack([a, b, m], axis=1)
    vals = np.stack([u[:, 0]-u[:, 2], u[:, 1]-u[:, 2], np.zeros_like(a)], axis=1)
    g0 = np.linalg.solve(mat, vals).transpose(0, 2, 1)

    def stress(g):
        e = (g+g.transpose(0, 2, 1))*.5
        return 2*mu*e + lam*e.trace(axis1=1, axis2=2)[:, None, None]*np.eye(3)

    delta = t.reshape(-1, 3, 3)-(stress(g0)@n[:, :, None]).transpose(0, 2, 1)
    traction = (mu*np.eye(3)*(m*n).sum(1)[:, None, None] +
                mu*m[:, :, None]*n[:, None, :] + lam*n[:, :, None]*m[:, None, :])
    r = np.linalg.solve(traction, delta.transpose(0, 2, 1)).transpose(0, 2, 1)
    g = (g0[:, None, :, :]+r[:, :, :, None]*m[:, None, None, :]).reshape(-1, 3, 3)
    st, eps = stress(g), (g+g.transpose(0, 2, 1))*.5
    i, j = [0, 1, 2, 1, 0, 0], [0, 1, 2, 2, 2, 1]
    q = st[:, i, j]/1.e6
    _, glued = interpolate(ids, bc, d, q, eps[:, i, j])
    # Output.f90 averages the collocation von Mises values at shared vertices.
    sx, sy, sz = q[:, :3].T
    vm = np.sqrt(.5*((sx-sy)**2+(sy-sz)**2+(sz-sx)**2 + 6*(q[:, 3:]**2).sum(axis=1)))
    vm = (np.bincount(ids, weights=vm)/np.bincount(ids))[ids]
    defect = max(float((abs((edge*n).sum(1))/np.linalg.norm(edge, axis=1)).max()) for edge in (a, b))
    values = dict(POINTS=xyz+glued[:, :3], Disp=glued[:, :3], Sigma_ij=glued[:, 3:9],
                  Epsilon_ij=glued[:, 9:], sigma_VM=vm[:, None])
    return values, dict(reversed=int(flip.sum()), nonorthogonality=defect)


def reconstruct(z, version, system, results, tables):
    for label, scale in {**SCALE, "P2A": 1.}.items():
        is_p2 = label == "P2A"
        case = "P2A" if is_p2 else "mean_z"
        _, bc, _, d, t, _, _ = vectors(z.read(case+"/vectors.bin"))
        ids, xyz = mesh(case, bc)
        bc = bc.copy()
        bc[:, 2::2] *= scale
        pred, info = recovery(ids, xyz, bc, d*scale, t*scale, 200.e9 if is_p2 else 210.e9,
                              version == "before")
        for rank in (RANKS if label == "mean" or (is_p2 and version != "before") else [4]):
            tag = f"{label}-n{rank}"
            actual = results[tag, "Results.vtk"]
            # Connectivity and headers were checked by vtk(), only fields are predicted.
            check = comparar(pred, {k: actual[k] for k in pred})
            errors = {k: v["max_abs"] for k, v in check["campos"].items()}
            tables["recovery"].append(dict(version=version, system=system, tag=tag, **info,
                                           passed=check["pasa"], excess=check["excesos"],
                                           relative_L2=check["L2"], **errors))
            exigir(check["pasa"], (version, system, tag, check["excesos"], errors))


def symmetry_and_order(version, system, data, tables):
    """Match physical vertices, preserving each file's validated VTK layout."""
    rows = tables["pairs"]
    name = version+"-"+system
    fields = ("POINTS", "Disp", "Sigma_ij", "Epsilon_ij", "sigma_VM")
    perm = np.arange(576).reshape(-1, 3)[:, [1, 0, 2]].ravel()
    for original, rev in (("P2A", "reverse_P2"), ("mean", "reverse_shear")):
        a = data[original+"-n4", "Results.vtk"]
        b = data[rev+"-n4", "Results.vtk"]
        match = {k: value[perm] if k in fields else value for k, value in b.items()}
        exigir(np.max(abs((a["POINTS"]-a["Disp"])-(match["POINTS"]-match["Disp"]))) < 1.e-12,
               "winding equivalence")
        compare_pair(rows, name+"-winding", original, rev, a, match)

    # The mirrored control uses a different triangulation. Compare reflected
    # values at identical geometric vertices, including all Voigt components.
    a = data["mirror-n4", "Results.vtk"]
    x = (a["POINTS"]-a["Disp"]).round(12)
    lookup = {}
    for i, point in enumerate(x):
        lookup.setdefault(tuple(point), []).append(i)
    exigir(len(lookup) == 98, "mirrored cube vertices")
    perm = np.empty(len(x), dtype=int)
    for (i, j, k), ids in lookup.items():
        opposite = lookup[i, j, 1-k]
        exigir(len(ids) == len(opposite), "mirror multiplicities")
        perm[ids] = opposite
    exigir(np.array_equal(perm[perm], np.arange(len(x))), "pairing")
    b = {k: value[perm] if k in fields else value for k, value in a.items()}
    b["POINTS"][:, 2] = 1-b["POINTS"][:, 2]
    b["Disp"][:, 2] *= -1
    for k in ("Sigma_ij", "Epsilon_ij"):
        b[k][:, 3:5] *= -1
    compare_pair(rows, name+"-symmetry", "mirror", "reflected fields", a, b)


def compare_pair(rows, kind, a, b, aa, bb, expected=True):
    c = comparar(aa, bb)
    row = dict(test=kind, left=a, right=b, passed=c["pasa"], relative_L2=c["L2"],
               excess=c["excesos"], total=c["total"])
    for field in ("POINTS", "Disp", "Sigma_ij", "Epsilon_ij", "sigma_VM"):
        values = c["campos"][field]
        row[field+"_max"] = values["max_abs"]
        row[field+"_excess"] = sum(values["excesos"])
    rows.append(row)
    if expected is not None:
        exigir(c["pasa"] == expected, (kind, a, b, c["excesos"], c["L2"]))


def unique(paths, digest):
    matches = [p for p, h in paths.items() if h == digest]
    exigir(len(matches) == 1, ("missing or repeated archive", digest))
    return matches[0]


def run(trials, shear, out):
    out.mkdir(parents=True)
    files = {p: fichero(p) for root, suffix in ((trials, "mean-z"), (shear, "shear"))
             for p in root.glob("*"+suffix+"-*.zip")}
    results = {}
    tables = {k: [] for k in ("runs", "shear", "P2", "recovery", "pairs")}
    pairs = tables["pairs"]
    for version in COMMITS:
        for os in SYSTEMS:
            with ZipFile(unique(files, HASHES[version][os])) as z:
                data = inspect(z, version, os, tables)
            results[version, os] = data
            with ZipFile(unique(files, ARTIFACT[os])) as trace:
                reconstruct(trace, version, os, data, tables)
                previous = vtk(trace.read("mean_z/Results/Results.vtk"), 576, "Results.vtk")
                for n in RANKS:
                    tag = f"mean-n{n}"
                    compare_pair(pairs, version+"-bordered", os+"-bordered", os+"-"+tag,
                                 previous, data[tag, "Results.vtk"])
        a, b = [results[version, os] for os in SYSTEMS]
        exigir(a.keys() == b.keys(), "platform coverage")
        for tag, file in a:
            compare_pair(pairs, version+"-platform", tag, file, a[tag, file], b[tag, file],
                         expected=tag != "native-n4")
        for group in GROUPS:
            members = [(f"{os}-n{n}", results[version, os][f"{group}-n{n}", "Results.vtk"])
                       for os in SYSTEMS for n in RANKS if (f"{group}-n{n}", "Results.vtk") in a]
            for (left, aa), (right, bb) in combinations(members, 2):
                compare_pair(pairs, version+"-"+group, left, right, aa, bb)
        for os in SYSTEMS:
            data = results[version, os]
            for n in RANKS if version != "before" else (4,):
                compare_pair(pairs, version+"-P2AB", f"{os}-P2A-n{n}", f"{os}-P2B-n{n}",
                             data[f"P2A-n{n}", "Results.vtk"], data[f"P2B-n{n}", "Results.vtk"])
    for os in SYSTEMS:
        a, b = [results[v, os] for v in ("before", "after")]
        for tag, file in a:
            compare_pair(pairs, "changed-normal-"+os, tag, file, a[tag, file], b[tag, file], expected=None)
    summary = {}
    for kind in sorted({r["test"] for r in pairs}):
        group = [r for r in pairs if r["test"] == kind]
        summary[kind] = dict(passed=sum(r["passed"] for r in group), total=len(group),
                             max_relative_L2=max(r["relative_L2"] for r in group),
                             excess=sum(r["excess"] for r in group))
    for name, rows in tables.items():
        tabla(out/(name+".csv"), rows)
    salida(out/"audit.json", dict(commits=COMMITS, artifacts=HASHES, traces=ARTIFACT, groups=summary,
                                  recovery_checks=len(tables["recovery"]),
                                  sample_within_limit=sum(r["sample_within_limit"] for r in tables["P2"]),
                                  area_within_limit=sum(r["area_within_limit"] for r in tables["P2"]),
                                  total_area_and_sample=len(tables["P2"])))
    print("Replayed three pinned experiments. The unrestrained controls are expected to disagree.")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    for key in ("trials", "shear", "out"):
        parser.add_argument(key, type=Path)
    run(**vars(parser.parse_args()))
