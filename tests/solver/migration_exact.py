"""Recheck one-step migration records using rational solves of logged systems.

Use both migration-<OS> and original solver-<OS> Actions archives. The recorded
systems belong to the new probes only. Bitwise agreement is tested before
describing a replay as an exact reproduction of an earlier VTK.
"""
from argparse import ArgumentParser
from contextlib import ExitStack
from pathlib import Path
import re
from zipfile import ZipFile

import numpy as np

from audit_e945c4c.lectura import comparar, exigir, fichero, huella, normalizar, salida, tabla, vtk
from p0_precision import MESH, MATERIAL, ROOT, exact_step, geometry, project
from profile_matrix import record

TRIAL = "686a0d427374601f9c02bb6292afb0bd2d241ac3"
CASES = ("legacy", "half", "auto-blas")
PATHS = ("old", "old-probe", "new-probe", "current")
NAME = "Results_1.vtk"


def read_block(raw):
    exigir(len(raw) == 8*(99+480*252), "expected exactly one step with 480 triangles")
    v = np.frombuffer(raw, "<f8")
    exigir(np.isfinite(v).all(), "nonfinite trace")
    return v[:90].reshape(6, 15, order="F"), v[90:99].reshape(3, 3), v[99:].reshape(480, 252)


def error(reference, measured):
    exigir(reference.shape == measured.shape and np.isfinite(measured).all() and
           np.isfinite(reference).all(), "incorrect shape or nonfinite field")
    delta = np.abs(measured-reference)
    ratio = delta/(1.e-9 + 1.e-6*np.abs(reference))
    return dict(values=delta.size, over=int((ratio > 1).sum()), max_abs_MPa=float(delta.max()),
                max_ratio=float(ratio.max()))


def effective(z, base):
    raw = normalizar(z.read(base+"Results/run_parameters.txt"))
    exigir(b"Active MPI processes: 2\n" in raw and b"Steps scheduled: 1\n" in raw,
           (base, "process or step mismatch"))
    _, body = raw.split(b"&BESLE_CONFIG")
    return huella(body)


def series(z, baseline, case, platform, groups, xyz, ids, out, rows, sites, deltas):
    report = record(z, "report.json")
    host = record(z, "host.json")
    exigir(host["commit"] == TRIAL and host["system"].lower().startswith(platform), "wrong probe")
    exigir(set(report) == {c+"/"+m for c in CASES for m in PATHS}, "incomplete probe")
    signature = {effective(baseline, prefix+case+"/") for prefix in ("matched-strict/", "")}
    original, current = ["matched-strict/"+case+"/", case+"/"]
    kernel, top, lower, observed, raw_hash = set(), {}, {}, {}, {}
    for mode in PATHS:
        label = case+"/"+mode
        item = report[label]
        is_probe = mode.endswith("-probe")
        mass = "inverse" if mode in ("old", "old-probe") else "ordered"
        post = "balanced" if mode == "current" else "legacy"
        base = label+"/"
        log = z.read(base+"BESLE.log").decode(errors="replace")
        exigir(item["exit"] == 0 and item["mass"] == mass and item["post"] == post and
               item["binary"] == host["probe" if is_probe else "binary"] and
               item["nml"]["sha256"] == huella(z.read(base+"BESLE.nml")) and
               "TOTAL PROCESSING TIME" in log and "MUMPS ERROR" not in log and
               set(re.findall(r"\bCore:\s*([\w-]+)", log)) == {item["kernel"]} and
               ("Stress recovery: balanced DGESV" in log) == (post == "balanced") and
               log.count("DRM mass ordered solve") == (0 if mass == "inverse" else 10), label)
        kernel.add(item["kernel"])
        signature.add(effective(z, base))
        for relative in (MESH, MATERIAL):
            expected = normalizar((ROOT / relative).read_bytes())
            exigir(normalizar(z.read(base+relative)) == expected and
                   normalizar(baseline.read(original+relative)) == expected, (label, relative))
        raw = z.read(base+"Results/"+NAME)
        raw_hash[mode] = huella(raw)
        observed[mode] = vtk(raw, 1440, NAME, item["result"])
        if is_probe:
            trace = z.read(base+"recovery.bin")
            exigir(huella(trace) == item["trace"]["sha256"], "probe digest")
            h, weights, block = read_block(trace)
            top[mass] = h, weights
            lower[mass] = block
    exigir(len(signature) == len(kernel) == 1 and
           (case == "auto-blas" or kernel == {"Sandybridge"}), "different input or kernel on paired runs")
    exigir(all(np.array_equal(a, b) for a, b in zip(top["inverse"], top["ordered"])),
           "material or interpolation changed")
    for key, folder in (("prior_inverse", original), ("prior_ordered", current),
                        ("historical", "baseline-strict/"+case+"/")):
        raw = baseline.read(folder+"Results/"+NAME)
        raw_hash[key] = huella(raw)
        observed[key] = vtk(raw, 1440, NAME)
    for key, data in observed.items():
        exigir(np.allclose(data["POINTS"]-data["Disp"], xyz, rtol=0, atol=1.e-15), (key, "P0 geometry"))
    exigir(comparar(observed["historical"], observed["prior_inverse"])["pasa"], "legacy comparator")
    ref = {k: d["Sigma_ij"] for k, d in observed.items()}
    exact = {}
    for mass, probe in (("inverse", "old-probe"), ("ordered", "new-probe")):
        h, weights = top[mass]
        block = lower[mass]
        inverse = project(block[:, 162:207], weights, groups)
        balanced = project(block[:, 207:], weights, groups)
        exigir(np.max(abs(balanced-ref[probe])) < 1.e-11, "probe VTK does not reproduce its trace")
        pristine, replayed = ("old", inverse) if mass == "inverse" else ("current", balanced)
        exigir(np.max(abs(ref[pristine]-replayed)) < 1.e-11, "pristine stress differs from probe")
        value = exact_step(h, weights, block, groups)
        exact[mass] = value
        np.save(out / f"{platform}-{case}-{mass}.npy", value, allow_pickle=False)
        for kind, stress in (("local_inverse", inverse), ("local_balanced", balanced),
                             ("native_endpoint", ref[pristine])):
            rows.append(dict(platform=platform, case=case, mass=mass, observed=kind,
                             **error(value, stress)))
    old, new = ref["historical"], ref["prior_ordered"]
    bad = np.abs(new-old) > 1.e-9 + 1.e-6*np.abs(old)
    strict = comparar(observed["historical"], observed["prior_ordered"])
    exigir(int(bad.sum()) == strict["excesos"], "non-stress violation in earlier comparison")
    for r, c in zip(*np.where(bad)):
        sites.append(dict(platform=platform, case=case, row=r+1, vertex=int(ids[r]), component=c+1,
                          prior_baseline=old[r,c], prior_current=new[r,c], probe_old=ref["old"][r,c],
                          probe_current=ref["current"][r,c], inverse_trace_exact=exact["inverse"][r,c],
                          ordered_trace_exact=exact["ordered"][r,c],
                          prior_limit_MPa=1.e-9+1.e-6*abs(old[r,c])))
    deltas.append(dict(platform=platform, case=case, kernel=next(iter(kernel)),
                       prior_excesses=strict["excesos"], prior_relative_l2=strict["L2"],
                       prior_inverse_identical=raw_hash["prior_inverse"] == raw_hash["old"],
                       prior_ordered_identical=raw_hash["prior_ordered"] == raw_hash["current"],
                       inverse_endpoint_vs_prior=comparar(observed["prior_inverse"],observed["old"])["excesos"],
                       ordered_endpoint_vs_prior=comparar(observed["prior_ordered"],observed["current"])["excesos"],
                       mass_only_over=error(exact["inverse"], exact["ordered"])["over"],
                       mass_only_max_MPa=error(exact["inverse"], exact["ordered"])["max_abs_MPa"],
                       prior_baseline_vs_inverse_trace=error(exact["inverse"], old)["over"],
                       prior_current_vs_ordered_trace=error(exact["ordered"], new)["over"],
                       inputs=next(iter(signature))))
    return dict(vtk=raw_hash,
                exact={m:fichero(out/f"{platform}-{case}-{m}.npy") for m in exact})


def run(folder, out):
    xyz, ids, groups = geometry()
    out.mkdir(parents=True, exist_ok=False)
    audit, results, sites, deltas = {}, [], [], []
    for platform in ("linux", "windows"):
        with ExitStack() as stack:
            def load(key):
                file, = folder.glob("*-"+key+"-"+platform+".zip")
                audit[file.name] = fichero(file)
                z = stack.enter_context(ZipFile(file))
                exigir(len(z.namelist()) == len(set(z.namelist())), "duplicate entries")
                return z

            z, baseline = load("migration"), load("solver")
            for case in CASES:
                audit[platform+"/"+case] = series(z, baseline, case, platform, groups, xyz, ids, out,
                                                   results, sites, deltas)
                print(deltas[-1], flush=True)
    tabla(out/"reference.csv", results)
    tabla(out/"comparisons.csv", deltas)
    if sites:
        tabla(out/"historical_sites.csv", sites)
    salida(out/"identity.json", audit)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("out", type=Path)
    opt = parser.parse_args()
    run(opt.folder, opt.out)
