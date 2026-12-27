"""Trace historical P0 stress deviations without overwriting the acceptance gate.

All 200 VTKs are compared, and exact calculations are restricted to the five
selected steps. Endpoint and recorder equality is reported independently.
"""
from argparse import ArgumentParser
from pathlib import Path
from zipfile import ZipFile
import re
import numpy as np

from audit_e945c4c.lectura import exigir, fichero, huella, normalizar, salida, tabla, vtk
from check_reference_fields import p0_stiffness
from normal_series import pair, save
from p0_dispatch_check import NAMES, package, sequence, log_check
from p0_inverse_check import (HASHES, TENSOR, as_q, check_build, error, geometry,
                              rational, record, replay, solve, tangential_solution, tolerance)
from p0_inverse_probe import CURRENT, FILES
from p0_precision import ROOT
from p0_series_probe import HISTORY, STEPS, WIDTH

TRIAL = "e18a9621887e9551061ed811e8df83c46ddd309e"
ARCHIVES = {
    "a": "279957e04cb8b1a23d9aeb81d65717091c4d54de67661532e68d4a512f3ead6d",
    "b": "ff37a8f9d35da284faf6cedb15352d5a1c904c926c211afe038d4a6322ed1109",
}
PACKAGE = "1f72af401d2fc279988c963ae314cc4b7f71870d02f9cdff6f8c7b2addcc6ddf"
PAIRS = (("archive", "installed"), ("archive", "history"), ("history", "history-trace"),
         ("standard", "standard-trace"), ("installed", "standard"), ("history", "standard"),
         ("archive", "history-trace"), ("installed", "standard-trace"))
MODES = {"history", "history-trace", "standard", "standard-trace"}


def read_series(z, cfg, sources):
    host, runs = record(z, "host.json"), record(z, "report.json")
    # In this pinned trial the workflow and probe both verified the checkout
    # before the probe reused the "history" key for its build inventory.
    # The GitHub artifact digests are checked before opening either ZIP.
    exigir(host["commit"] == TRIAL and set(runs) == MODES and
           host["system"].startswith("Windows"), "trial identity")
    if "history_commit" in host:
        exigir(host["history_commit"] == HISTORY, "historical checkout")
    check_build(z, "standard", 22)
    fast = set()
    for row in record(z, "history-build.json"):
        command = row["command"].replace("\\", "/")
        if "CMakeFiles/BESLE.dir/" not in command:
            continue
        name = row["file"].replace("\\", "/").split("/")[-1]
        flags = command.split()
        math = [f for f in flags if f in ("-ffast-math", "-fno-fast-math")]
        strict = name in ("Model_inputs.f90", "Set_parameters.f90")
        exigir(name not in fast and math[-1:] == ["-fno-fast-math" if strict else "-ffast-math"] and
               [x for x in flags if x.startswith("-O")][-1:] == ["-O3"], name)
        fast.add(name)
    exigir(len(fast) == 21, "historical sources")
    traces, libraries, cores = {}, {}, set()
    for name in sorted(MODES):
        mode = name.split("-")[0]
        hist = mode == "history"
        flag = name.endswith("-trace")
        tag = name+"/"
        run = runs[name]
        raw = record(z, tag+"runtime.json")
        log = z.read(tag+"BESLE.log").decode(errors="replace")
        log_check(log, name)
        core, = run["kernels"]
        cores.add(core)
        settings = raw["settings"]
        exigir(run["completed"] and run["exit"] == raw["exit"] == 0 and len(run["vtk"]) == 200 and
               run["ranks"] == run["rank_traces"] == len(raw["rank_modules"]) == 2 and
               "OPENBLAS_CORETYPE" not in settings and
               all(settings[k] == "1" for k in ("GOTO_NUM_THREADS", "MKL_NUM_THREADS",
                   "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS")) and
               raw["binary"] == host[mode]["trace" if flag else "binary"] and
               host[mode]["source"]["sha256"] in HASHES["ref" if hist else "now"] and
               re.findall(r"\bCore:\s*([\w-]+)", log) == [core, core], name)
        if hist:
            exigir(settings["BESLE_DRM_MASS"] == "inverse" and
                   settings["BESLE_STRESS_RECOVERY"] == "legacy", name+" historical profile")
        else:
            exigir(log.count("DRM mass ordered solve") == 10 and "Stress recovery: balanced DGESV" in log
                   and "BESLE_STRESS_RECOVERY" not in settings and "BESLE_DRM_MASS" not in settings, name)
        for paths in raw["rank_modules"].values():
            dll = [raw["modules"][path]["name"].lower() for path in paths]
            exigir("msmpi.dll" in dll and dll.count("libopenblas.dll") == 1, name+" rank libraries")
        libraries[name] = {v["name"].lower():v["sha256"] for v in raw["modules"].values()}
        exigir(normalizar(z.read(tag+"BESLE.nml")) == normalizar(cfg), name+" P0 input")
        for f in FILES:
            exigir(normalizar(z.read(tag+f)) == normalizar((ROOT/f).read_bytes()), name+" "+f)
        sources[name] = sequence(z, tag+"Results/", {v["name"]:v["sha256"] for v in run["vtk"]})
        exigir((tag+"series.bin" in z.namelist()) == flag, name+" trace presence")
        if flag:
            blob = z.read(tag+"series.bin")
            size = 8*(9+480*WIDTH[mode])
            exigir(huella(blob) == run["trace"]["sha256"] and len(blob) == size*len(STEPS), name+" trace")
            traces[mode] = {s:blob[j*size:(j+1)*size] for j, s in enumerate(STEPS)}
    exigir(len(cores) == 1 and all(libraries[k] == libraries[k+"-trace"] for k in WIDTH), "changed execution")
    return dict(cpu=host["cpu"], kernel=cores.pop(), libraries=libraries,
                system=host["system"], commit=host["commit"], history=HISTORY,
                history_source="pinned workflow and runtime checkout checks",
                history_build=host["history"], standard_build=host["standard"]), traces


def direct(raw, groups):
    """Read and independently verify the actual scaled solver's unmodified inputs."""
    buf = np.frombuffer(raw, "<f8")
    exigir(len(buf) == 9+480*315 and np.isfinite(buf).all(), "standard trace")
    w = as_q(buf[:9].reshape(3, 3))
    nodal = np.empty((2, 1440, 6), dtype=object)
    for i, r in enumerate(buf[9:].reshape(480, 315)):
        a = r[:225].reshape(15, 15, order="F")
        b = r[225:270].reshape(15, 3, order="F")
        x = r[270:].reshape(15, 3, order="F")
        exact = tangential_solution(a, b)
        exigir(np.array_equal(exact, solve(a, b)[:6]), ("standard solution", i+1))
        nodal[:, 3*i:3*i+3, :] = w @ np.stack((exact, as_q(x[:6]))).transpose(0, 2, 1)
    projected = np.empty_like(nodal)
    for rows in groups:
        projected[:, rows, :] = (nodal[:, rows, :].sum(axis=1)/(len(rows)*1000000))[:, None, :]
    return projected


def signed_budget(values):
    """Signed, exactly telescoping contributions to a fixed archive-to-installer gap."""
    names = ("archive_to_rebuild", "history_instrumentation", "history_export",
             "product", "inverse", "changed_system", "direct_solve", "standard_export",
             "standard_instrumentation", "rebuild_to_installed")
    exigir(len(values) == len(names)+1, "incomplete budget")
    terms = {name:b-a for name, a, b in zip(names, values, values[1:])}
    exigir(sum(terms.values()) == values[-1]-values[0], "rational series closure")
    return {k+"_MPa":float(v) for k, v in terms.items()}


def fixed_limits(left, right, truth, flag):
    """Check both endpoints against the same exact field and archived radii.

    Keep the gate's binary64 radii. Only round the reported ratios. Compare
    masks as well as counts, so a shift to new locations remains visible.
    """
    limit = as_q(tolerance(left))
    old = abs(as_q(left) - truth) / limit
    current = abs(as_q(right) - truth) / limit
    bad = old > 1
    return dict(values=left.size, archive_over=int(bad.sum()),
                missed=int((flag & ~bad).sum()), extra=int((bad & ~flag).sum()),
                installed_over=int((current > 1).sum()),
                archive_min_flagged_ratio=float(old[flag].min()) if flag.any() else None,
                archive_max_other_ratio=float(old[~flag].max()) if not flag.all() else None,
                installed_max_ratio=float(current.max()))


def material_terms(x, y, ex, ey, factor):
    """Split the two archived VTK endpoints without using any rebuilt data."""
    strain = factor * (ey - ex)
    residual = (y - factor * ey) - (x - factor * ex)
    exigir(strain + residual == y - x, "archived constitutive balance")
    return dict(strain_MPa=float(strain), residual_MPa=float(residual))


def explain(step, fields, traces, records):
    xyz, ids, groups = geometry()
    q = {k:v["Sigma_ij"] for k, v in fields.items()}
    factor = rational(p0_stiffness()[0, 0])
    for field in fields.values():
        exigir(abs(field["POINTS"] - field["Disp"] - xyz).max() < 1.e-15, "unexpected geometry")
    hist, _ = replay(traces["history"][step], groups)
    new = direct(traces["standard"][step], groups)
    for name, block in (("history", hist), ("standard", new)):
        truth, computed = block[0].astype(float), block[-1].astype(float)
        delta = error(computed, q[name+"-trace"])
        exigir(delta["max_abs_MPa"] < 1.e-10, (name, step, "recorded array and VTK differ"))
        for what in (name, name+"-trace", "archive" if name == "history" else "installed"):
            records["local"].append(dict(step=step, method=name, vtk=what, export_MPa=delta["max_abs_MPa"],
                                         **error(truth, q[what])))
    base, product, logged = hist
    end, solved = new
    left, right = q["archive"], q["installed"]
    lim = tolerance(left)
    flag = abs(right-left)>lim
    for name, exact in (("history", base), ("standard", end)):
        records["endpoints"].append(dict(step=step, method=name,
            **fixed_limits(left, right, exact, flag)))
    inverse_only = (base-product).astype(float)
    systems = (end-base).astype(float)
    inv_bad, sys_bad = abs(inverse_only)>lim, abs(systems)>lim
    counter = abs(right-base.astype(float))>lim
    records["counts"].append(dict(step=step, original=int(flag.sum()), inverse_over=int(inv_bad.sum()),
        systems_over=int(sys_bad.sum()), only_inverse=int((flag & inv_bad & ~sys_bad).sum()),
        only_systems=int((flag & sys_bad & ~inv_bad).sum()), both=int((flag & inv_bad & sys_bad).sum()),
        neither=int((flag & ~inv_bad & ~sys_bad).sum()),
        installed_vs_exact_history_fixed_limit=int(counter.sum()),
        same_sites_after_direct=int((counter & flag).sum()), different_sites_after_direct=int((counter & ~flag).sum())))
    for v, j in sorted({(int(ids[i]), int(j)) for i, j in zip(*np.where(flag))}):
        rows = groups[v]
        i = int(rows[0])
        exigir(all(np.all(f[rows, j] == f[i, j]) for f in q.values()), "regional duplicates")
        def item(k):
            return rational(q[k][i, j])
        chain = [item("archive"), item("history"), item("history-trace"), logged[i, j], product[i, j],
                 base[i, j], end[i, j], solved[i, j], item("standard-trace"), item("standard"), item("installed")]
        strains = [fields[key]["Epsilon_ij"][rows, j] for key in ("archive", "installed")]
        exigir(all(np.all(e == e[0]) for e in strains), "regional strain duplicates")
        terms = material_terms(chain[0], chain[-1], rational(strains[0][0]), rational(strains[1][0]), factor)
        records["sites"].append(dict(step=step, region=i//144+1, vertex=v+1, tensor=TENSOR[j],
              rows=[int(r)+1 for r in rows], count=len(rows), x_mm=xyz[i, 0]*1000, y_mm=xyz[i, 1]*1000,
              z_mm=xyz[i, 2]*1000, reference_MPa=float(chain[0]), installed_MPa=float(chain[-1]),
              difference_MPa=float(chain[-1]-chain[0]), limit_MPa=lim[i, j],
              archive_matches_at_site=chain[0] == chain[1] == chain[2],
              installed_matches_at_site=chain[-1] == chain[-2] == chain[-3],
              exact_history_MPa=float(base[i, j]), exact_standard_MPa=float(end[i, j]),
              **terms, **signed_budget(chain)))


def run(data, output, host):
    output.mkdir(parents=True)
    src, rows = {}, []
    records = {"local":[], "sites":[], "counts":[], "endpoints":[]}
    archive = data/"first/baseline.zip"
    installer, = (data/"final").glob("*-besle-2.1.1-windows-x64.zip")
    path, = data.glob("*-stress-series-"+host+".zip")
    exigir(fichero(installer) == PACKAGE, "installer identity")
    exigir(fichero(path) == ARCHIVES[host], "series artifact identity")
    with ZipFile(archive) as old, ZipFile(installer) as latest, ZipFile(path) as z:
        exigir(len(z.namelist()) == len(set(z.namelist())), "duplicate entries")
        prior, src["archive"], cfg = package(old, True)
        installed, src["installed"], nml = package(latest, False)
        exigir(cfg == nml and prior["commit"] == HISTORY and installed["commit"] == CURRENT, "revisions")
        meta, traces = read_series(z, cfg, src)
        meta.update(archive=fichero(archive), installer=fichero(installer), artifact=fichero(path), file=path.name)
        salida(output/"origin.json", meta)
        for i, name in enumerate(NAMES, 1):
            cache, fields, sha = {}, {}, {}
            for k, (volume, prefix, sums) in src.items():
                raw = volume.read(prefix+name)
                h = huella(raw)
                exigir(sums is None or h == sums[name], k+" hash")
                if h not in cache:
                    cache[h] = vtk(raw, 1440, name)
                fields[k], sha[k] = cache[h], h
            for a, b in PAIRS:
                pair(rows, a+" vs "+b, i, fields[a], fields[b])
                rows[-1]["identical"] = sha[a] == sha[b]
            if i in STEPS:
                print(host, "local analysis", i, flush=True)
                explain(i, fields, traces, records)
    summary = save(output, "full", rows, 200)
    for label, result in summary.items():
        result["identical"] = sum(r["identical"] for r in rows if r["pair"] == label)
    gate = [r for r in rows if r["pair"] == "archive vs installed" and not r["passed"]]
    exigir(tuple(r["step"] for r in gate) == STEPS and all(r["excess"] == r["Sigma_ij_excess"] == c["original"]
           for r, c in zip(gate, records["counts"])), "changed historical sites")
    exigir(sum(r["count"] for r in records["sites"]) == sum(r["excess"] for r in gate), "site count")
    for name, block in records.items():
        tabla(output/(name+".csv"), block)
    salida(output/"summary.json", summary)
    print(host, meta["cpu"], meta["kernel"], [(k, v["passed"], v["identical"]) for k, v in summary.items()])
    return int(any(v["passed"] != 200 for v in summary.values()))


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("data", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("host", choices=("a", "b"))
    raise SystemExit(run(**vars(p.parse_args())))
