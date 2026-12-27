"""Local P0 inverse audit. This is independent of, and cannot approve, acceptance.py.

Reconstruct the exact solution and the exact application of the *computed*
inverse to the recorded local loads. Keep all arithmetic rational through
interpolation and within-region averaging. Only round differences for export.
"""
from argparse import ArgumentParser
from pathlib import Path
import re
from zipfile import ZipFile

import numpy as np

from acceptance import TOLERANCE
from audit_e945c4c.lectura import comparar, exigir, fichero, huella, normalizar, salida, tabla, vtk
from migration_exact import error
from p0_inverse_probe import BASE, CASES, FILES, MODES, TRACE_BYTES
from p0_precision import ROOT, geometry, rational, solve
from profile_matrix import record

TRIAL = "6b3eb44e0f8641da422350acdd3eec5ab91d7576"
ARCHIVES = {
    "linux": "eb04383886e77789e741c9a9eaceeef3644c7bbc7fbc74c83f6986197b4cddd1",
    "windows": "b019b46b3205672673226cbb150bb16e19896769c564bc00011e205ddaed9a99",
}
VTK = "Results_1.vtk"
HASHES = {
    "ref": {"bbe7362f7b87e13d2a8ff16d9bd8e0f75088beb89b0cbddcc2abae6f02baffc5",
            "af89f30a7e5ad62dd8c796c87241b7bf6c2d78d56376b44aa5df8fda2436b155"},
    "now": {"d6a49843af64a0c13366535b55549ed0579f8f49aa1ec5cbc1acff52add3e84b",
            "ca689596889d91964a7d57f01a3524361f87efd8596920a857a87676da32a587"},
}
TENSOR = ("11", "22", "33", "23", "13", "12")
TRACE = (("reference-trace", "reference", "balanced-inverse"),
         ("ordered-trace", "ordered-legacy", "standard"))


def unpack(data):
    exigir(len(data) == TRACE_BYTES, "P0 trace length")
    raw = np.frombuffer(data, "<f8")
    exigir(np.isfinite(raw).all(), "nonfinite trace")
    block = raw[9:].reshape(480, 540)
    result = []
    for start, n in ((0, 15), (225, 15), (450, 3), (495, 3)):
        result.append(block[:, start:start+15*n].reshape(480, n, 15).transpose(0, 2, 1))
    return raw[:9].reshape(3, 3), *result


def tolerance(x):
    return TOLERANCE["atol"] + TOLERANCE["rtol"]*abs(x)


def as_q(a):
    return np.array([[rational(v) for v in row] for row in a], dtype=object)


def tangential_solution(a, b):
    """Independent rational kinematic construction for E=200 GPa and nu=0.

    The two tangent equations prescribe G in the surface plane. Use a dual
    basis for that plane. Complete G by a rank-one term w x v^T where v is
    the cross product. The recorded traction normal n need not be parallel
    to v. Solve (v.n) w + v (n.w) = 2 t/E - (G0 + G0.T) n for w.
    """
    e = rational(2.e11)
    s, t = as_q(a[[9, 12]][:, [6, 13, 11]])
    n = as_q(a[6:7, [0, 5, 4]])[0]
    rhs = as_q(b)
    v = np.array([s[1]*t[2]-s[2]*t[1], s[2]*t[0]-s[0]*t[2], s[0]*t[1]-s[1]*t[0]], dtype=object)
    det, d = v @ v, v @ n
    exigir(det > 0 and d != 0, "degenerate P0 geometry")
    dual_s = (s*(t @ t) - t*(s @ t))/det
    dual_t = (t*(s @ s) - s*(s @ t))/det
    result = []
    for j in range(3):
        g0 = np.outer(rhs[9:12, j], dual_s) + np.outer(rhs[12:15, j], dual_t)
        r = 2*rhs[6:9, j]/e - (g0 + g0.T) @ n
        w = (r - v*((n @ r)/(2*d)))/d
        g = g0 + np.outer(w, v)
        stress = (g+g.T)*(e/2)
        result.append(stress[[0, 1, 2, 1, 0, 0], [0, 1, 2, 2, 2, 1]])
    return np.array(result, dtype=object).T


def local(a, inv, b, x):
    exact = np.array(solve(a, b)[:6], dtype=object)
    exigir(np.array_equal(exact, tangential_solution(a, b)), "independent local reconstruction")
    applied = as_q(inv[:6]) @ as_q(b)
    return np.stack([exact, applied, as_q(x[:6])])


def condition(a):
    """Infinity-norm condition numbers of recorded and scaled binary64 matrices.

    The scaling changes the units of the local variables. These are matrix
    diagnostics, not ratios of measured physical errors.
    """
    def kappa(m):
        inverse = np.asarray(solve(m, np.eye(15)), dtype=object)
        return float(abs(as_q(m)).sum(axis=1).max() * abs(inverse).sum(axis=1).max())

    scaled = a.copy()
    scale = abs(a[:6, 6:]).max()
    scaled[:, :6] *= scale
    largest = abs(scaled).max(axis=1)
    exigir(scale > 0 and (largest > 0).all(), "invalid P0 scale")
    scaled /= largest[:, None]
    return kappa(a), kappa(scaled)


def replay(raw, groups):
    interp, operators, inverses, rhs, logged = unpack(raw)
    weights = as_q(interp)
    nodal = np.empty((3, 1440, 6), dtype=object)
    for i, (a, v, b, x) in enumerate(zip(operators, inverses, rhs, logged)):
        result = local(a, v, b, x)
        nodal[:, 3*i:3*i+3, :] = weights @ result.transpose(0, 2, 1)
    projected = np.empty_like(nodal)
    for rows in groups:
        avg = nodal[:, rows, :].sum(axis=1) / (len(rows)*1000000)
        projected[:, rows, :] = avg[:, None, :]
    return projected, nodal


def check_build(z, kind, count):
    sources = set()
    for row in record(z, kind+"-build.json"):
        command = row["command"].replace("\\", "/")
        if "CMakeFiles/BESLE.dir/" not in command:
            continue
        flags = command.split()
        name = row["file"].replace("\\", "/").split("/")[-1]
        exigir(name not in sources and "-ffast-math" not in flags and "-fno-fast-math" in flags and
               [s for s in flags if s.startswith("-O")][-1:] == ["-O3"] and
               [s for s in flags if s.startswith("-ffp-contract=")][-1:] == ["-ffp-contract=off"], name)
        sources.add(name)
    exigir(len(sources) == count, (kind, "source files", len(sources)))


def inputs(z, host, report, case, xyz):
    fields, traces, hashes, cores, modules = {}, {}, {}, set(), set()
    old = (ROOT.parent/"tests/solver/config/legacy.nml").read_bytes()
    current = (ROOT/"BESLE.nml").read_bytes()
    for name, (kind, mass, recovery, traced) in MODES.items():
        label = case+"/"+name
        p = label+"/"
        item = report[label]
        runtime = record(z, p+"runtime.json")
        log = z.read(p+"BESLE.log").decode(errors="replace")
        core = item["kernel"]
        cores.add(core)
        settings = runtime["settings"]
        exigir(runtime["exit"] == 0 and
               host[kind]["trace" if traced else "binary"] == item["binary"] == runtime["binary"] and
               (item["mass"], item["post"]) == (mass, recovery) and
               [int(i) for i in re.findall(r"STEP :\s*(\d+)", log)] == [1] and
               re.findall(r"Active MPI processes:\s*(\d+)", log) == ["2"] and
               "TOTAL PROCESSING TIME" in log and "MUMPS ERROR" not in log and
               ("Stress recovery: balanced DGESV" in log) == (recovery == "balanced") and
               log.count("DRM mass ordered solve") == (10 if mass == "ordered" else 0) and
               re.findall(r"\bCore:\s*([\w-]+)", log) == [core, core], label+" execution")
        exigir(settings.get("OPENBLAS_CORETYPE") == (None if case.startswith("auto-") else "Sandybridge")
               and all(settings[k] == "1" for k in ("GOTO_NUM_THREADS", "MKL_NUM_THREADS",
                  "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS")), label+" threading")
        exigir(len(runtime["rank_modules"]) == 2 and
               settings.get("BESLE_STRESS_RECOVERY") == (None if name == "standard" else recovery) and
               settings.get("BESLE_DRM_MASS") == (None if name == "standard" else mass), label+" profile")
        for paths in runtime["rank_modules"].values():
            libraries = [runtime["modules"][k]["name"].lower() for k in paths]
            exigir(sum("openblas" in k for k in libraries) == 1 and
                   any("mpi" in k for k in libraries), label+" rank modules")
        # The historical Linux binary is not linked against libgomp.
        modules.add(tuple(sorted((r["name"], r["sha256"]) for r in runtime["modules"].values()
                                 if not r["name"].startswith("libgomp"))))
        nml = old if kind == "ref" or case in ("legacy", "auto-full") else current
        if case in ("half", "auto-blas"):
            nml = nml.replace(b"1.0000000000000000d8", b"5.0000000000000000d7")
        exigir(normalizar(z.read(p+"BESLE.nml")) == normalizar(nml) and
               item["nml"]["sha256"] == huella(z.read(p+"BESLE.nml")), label+" input")
        for path in FILES:
            exigir(normalizar(z.read(p+path)) == normalizar((ROOT/path).read_bytes()), label+path)
        raw = z.read(p+"Results/"+VTK)
        fields[name] = vtk(raw, 1440, VTK, item["vtk"])
        hashes[name] = huella(raw)
        exigir(abs(fields[name]["POINTS"]-fields[name]["Disp"]-xyz).max() < 1.e-15, label+" geometry")
        exigir((p+"local.bin" in z.namelist()) == traced, label+" trace")
        if traced:
            traces[name] = z.read(p+"local.bin")
            exigir(item["data"]["sha256"] == huella(traces[name]), label+" trace digest")
    exigir(len(modules) == 1 and len(cores) == 1 and
           (case.startswith("auto-") or cores == {"Sandybridge"}), case+" kernels or libraries")
    return fields, traces, hashes, cores.pop(), modules


def diagnose(platform, case, core, fields, traces, hashes, records, output):
    xyz, ids, groups = geometry()
    label = dict(platform=platform, case=case, kernel=core)
    compare = records["comparisons"]
    before = len(compare)
    for a, b, purpose in (
            ("reference", "standard", "migration"), ("reference", "matched", "matched"),
            ("reference", "reference-trace", "historical probe"),
            ("ordered-legacy", "ordered-trace", "ordered probe"),
            ("matched", "balanced-inverse", "recovery at inverse mass"),
            ("ordered-legacy", "standard", "recovery at ordered mass"),
            ("matched", "ordered-legacy", "mass at legacy recovery"),
            ("balanced-inverse", "standard", "mass at balanced recovery")):
        c = comparar(fields[a], fields[b])
        compare.append(dict(**label, purpose=purpose, left=a, right=b, identical=hashes[a] == hashes[b],
                            passed=c["pasa"], over=c["excesos"], relative_l2=c["L2"],
                            stress_over=sum(c["campos"]["Sigma_ij"]["excesos"]),
                            max_displacement_m=c["campos"]["Disp"]["max_abs"]))
    ref = {k:v["Sigma_ij"] for k, v in fields.items()}
    em = {}
    for traced, clean, balanced in TRACE:
        values, nodal = replay(traces[traced], groups)
        matrices = unpack(traces[traced])[1]
        for index in sorted({int(row)//3 for row in groups[ids[866]]}):
            raw_cond, scaled_cond = condition(matrices[index])
            records["condition"].append(dict(**label, trace=traced, triangle=index+1,
                infinity_raw=raw_cond, infinity_scaled=scaled_cond))
        em[traced] = values, nodal
        exact, applied, logged = values
        true = exact.astype(float)
        name = f"{platform}-{case}-{traced}.npy"
        np.save(output/name, true, allow_pickle=False)
        for kind, measured in (("exact application", applied.astype(float)), ("logged solution", logged.astype(float)),
                               (traced, ref[traced]), (clean, ref[clean]), (balanced, ref[balanced])):
            records["errors"].append(dict(**label, trace=traced, measured=kind, **error(true, measured)))
        replay_error = error(logged.astype(float), ref[traced])
        exigir(replay_error["max_abs_MPa"] < 1.e-11, traced+" VTK replay")
        inv_delta, mul_delta = applied-exact, logged-applied
        records["stages"].append(dict(**label, trace=traced,
            max_inverse_MPa=float(abs(inv_delta).max()), max_product_MPa=float(abs(mul_delta).max()),
            max_output_MPa=replay_error["max_abs_MPa"],
            trace_identical=hashes[clean] == hashes[traced],
            trace_vs_clean_MPa=float(abs(ref[traced]-ref[clean]).max()),
            inverse_over=int((abs(inv_delta.astype(float)) > tolerance(true)).sum()),
            product_over=int((abs(mul_delta.astype(float)) > tolerance(true)).sum()),
            exact_sha256=fichero(output/name)))
    orig, local_before = em["reference-trace"]
    ordered, local_after = em["ordered-trace"]
    records["mass"].append(dict(**label, **error(orig[0].astype(float), ordered[0].astype(float))))
    x, y = ref["reference"], ref["standard"]
    hits = abs(y-x) > tolerance(x)
    exigir(int(hits.sum()) == compare[before]["over"], case+" unaccounted field")
    # Include the same vertex even on a host where migration passes. Inspect
    # every additional violating site, not only the known region-7 corner.
    sites = {(int(ids[r]), int(j)) for r, j in zip(*np.where(hits))}
    sites.update((int(ids[866]), j) for j in (1, 2))
    for vertex, j in sorted(sites):
        rows = groups[vertex]
        i = int(rows[0])
        exigir(all(np.all(t[rows, j] == t[i, j]) for t in (x, y, ref["reference-trace"])), "duplicate VTK rows")
        # Compute signed changes from the pristine historical VTK to Standard.
        a, b, c = orig[:, i, j]
        d = ordered[0, i, j]
        start, mid, end = [rational(t[i, j]) for t in (x, ref["reference-trace"], y)]
        terms = dict(probe_MPa=mid-start, output_MPa=c-mid, product_MPa=b-c, inverse_MPa=a-b,
                     systems_MPa=d-a, standard_MPa=end-d)
        exigir(sum(terms.values()) == end-start, "rational budget")
        info = dict(**label, region=i//144+1, vertex=vertex+1, tensor=TENSOR[j],
                    x_mm=xyz[i, 0]*1000, y_mm=xyz[i, 1]*1000, z_mm=xyz[i, 2]*1000)
        records["sites"].append(dict(**info, rows=[int(r)+1 for r in rows], historical_MPa=x[i, j],
            current_MPa=y[i, j], difference_MPa=float(end-start), limit_MPa=tolerance(x[i, j]),
            over=bool(hits[i, j]), inverse_direct_MPa=float(a), ordered_direct_MPa=float(d),
            **{k:float(v) for k, v in terms.items()}))
        for r in rows:
            aa, bb, cc = local_before[:, r, j]
            dd = local_after[0, r, j]
            scale = len(rows)*1000000
            records["elements"].append(dict(**info, row=int(r)+1, triangle=int(r)//3+1,
                node=int(r)%3+1, product_MPa=float((bb-cc)/scale), inverse_MPa=float((aa-bb)/scale),
                systems_MPa=float((dd-aa)/scale)))
    print(platform, case, core, "migration", int(hits.sum()), "trace identical",
          hashes["reference"] == hashes["reference-trace"], hashes["ordered-legacy"] == hashes["ordered-trace"],
          flush=True)


def run(data, output, platforms=("linux", "windows")):
    output.mkdir(parents=True, exist_ok=False)
    records = {k:[] for k in ("comparisons", "errors", "stages", "mass", "sites", "elements", "condition")}
    inputs_by_host, metadata = {}, {}
    for platform in platforms:
        path, = data.glob("*-local-"+platform+".zip")
        exigir(fichero(path) == ARCHIVES[platform], platform+" artifact")
        with ZipFile(path) as z:
            exigir(len(z.namelist()) == len(set(z.namelist())), "duplicate entries")
            host, report = record(z, "host.json"), record(z, "report.json")
            exigir(host["commit"] == TRIAL and host["reference_commit"] == BASE and
                   host["system"].lower().startswith(platform), "wrong trial")
            exigir(set(report) == {c+"/"+n for c in CASES for n in MODES}, "incomplete case matrix")
            for kind, count in (("ref", 20), ("now", 22)):
                exigir(host[kind]["source"]["sha256"] in HASHES[kind], kind+" source")
                check_build(z, kind, count)
            metadata[platform] = dict(file=path.name, sha256=fichero(path), cpu=host["cpu"],
                system=host["system"], commit=host["commit"], reference_commit=host["reference_commit"], cases={})
            xyz = geometry()[0]
            for case in CASES:
                observed, traces, hashes, kernel, modules = inputs(z, host, report, case, xyz)
                metadata[platform]["cases"][case] = dict(kernel=kernel, files=hashes,
                                                          numerical_modules=dict(next(iter(modules))))
                inputs_by_host[platform, case] = observed
                diagnose(platform, case, kernel, observed, traces, hashes, records, output)
    pairs = []
    if len(platforms) == 2:
        for case in CASES:
            for mode in MODES:
                c = comparar(inputs_by_host["linux", case][mode], inputs_by_host["windows", case][mode])
                pairs.append(dict(case=case, mode=mode, passed=c["pasa"], over=c["excesos"], relative_l2=c["L2"]))
        tabla(output/"platforms.csv", pairs)
    for name, data_rows in records.items():
        tabla(output/(name+".csv"), data_rows)
    migrated = [r for r in records["comparisons"] if r["purpose"] == "migration"]
    summary = dict(origins=metadata, complete_cases=len(migrated), limits=TOLERANCE,
        local_systems=len(records["stages"])*480, load_vectors=len(records["stages"])*480*3,
        exact_tangent_check=True, identical_traces=sum(r["trace_identical"] for r in records["stages"]),
        trace_count=len(records["stages"]), strict_passed=sum(r["passed"] for r in migrated),
        strict_components=sum(r["over"] for r in migrated),
        standard_direct_over=sum(r["over"] for r in records["errors"] if r["measured"] == "standard"),
        max_standard_direct_MPa=max(r["max_abs_MPa"] for r in records["errors"] if r["measured"] == "standard"))
    salida(output/"summary.json", summary)
    return int(any(not r["passed"] for r in records["comparisons"] + pairs)
               or summary["standard_direct_over"] > 0 or summary["identical_traces"] != summary["trace_count"])


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("data", type=Path)
    p.add_argument("output", type=Path)
    raise SystemExit(run(**vars(p.parse_args())))
