"""Recheck the P0 history matrix against the archived and current installers.

Use the two history-matrix archives from the same build as the package.
An optional precision folder contains the outputs of p0_precision.py for
linux and windows. All comparisons with those fixed-kernel systems are
cross-run diagnostics. Only the probe itself has identical local equations.
"""
from argparse import ArgumentParser
import json
from pathlib import Path
import re
from zipfile import ZipFile

import numpy as np

from audit_e945c4c.lectura import exigir, fichero, huella, normalizar, salida, tabla, vtk
from p0_precision import MESH, MATERIAL, ROOT, geometry
from profile_matrix import check_series, record

HISTORY = "f338c966fc9357b2915934f80e24dcbf901d646a"
STOCK = "runtime-edit/modified-results/"
PKG = "packaging-tests/"
FACTORS = {
    "past-fast": ("legacy", "inverse"),
    "past-strict": ("legacy", "inverse"),
    "current-fast": ("legacy", "inverse"),
    "current-strict": ("legacy", "inverse"),
    "balanced-inverse": ("balanced", "inverse"),
    "legacy-ordered": ("legacy", "ordered"),
    "balanced-transpose": ("balanced", "solve"),
    "standard": (None, None),
}


def builds(z):
    modes = {}
    for label, path in (("past-fast","build-history"), ("past-strict","build-history-strict"),
                        ("current-fast","build-fast"), ("current-strict","build")):
        modes[label] = {}
        previous = label.startswith("past")
        fast = label.endswith("fast")
        for row in record(z, path+".json"):
            cmd = row["command"].replace("\\", "/")
            if "CMakeFiles/BESLE.dir/" not in cmd:
                continue
            name = Path(row["file"].replace("\\", "/")).name
            flags = cmd.split()
            expected = fast and name not in ("Model_inputs.f90", "Set_parameters.f90")
            math = [x for x in flags if x in ("-ffast-math", "-fno-fast-math")]
            contract = [x for x in flags if x.startswith("-ffp-contract=")]
            exigir(name not in modes[label] and
                   [x for x in flags if x.startswith("-O")][-1:] == ["-O3"] and
                   math[-1:] == (["-ffast-math"] if expected else ["-fno-fast-math"]) and
                   contract == ([] if previous and fast else ["-ffp-contract=off"]), (label, name))
            modes[label][name] = math[-1]
        exigir(len(modes[label]) == (21 if previous else 22), label)
    return modes


def controls(z, nml, commit, sources):
    host = record(z, "host.json")
    exigir(host["historical_commit"] == HISTORY and host["commit"] == commit, "Source mismatch")
    report = record(z, "report.json")
    exigir(report.keys() == FACTORS.keys(), "Unexpected history matrix")
    kernels, modules, executables = set(), set(), {}
    for label, (recovery, mass) in FACTORS.items():
        trial = report[label]
        prefix = label+"/"
        trace = record(z, prefix+"runtime.json")
        env = trace["settings"]
        log = z.read(prefix+"BESLE.log").decode(errors="replace")
        actual = sorted(set(re.findall(r"\bCore:\s*([\w-]+)", log)))
        exigir(trial["completed"] and trial["exit"] == trace["exit"] == 0 and
               trial["ranks"] == trial["rank_traces"] == len(trace["rank_modules"]) == 2 and
               len(actual) == 1 and actual == trial["kernels"] and "OPENBLAS_CORETYPE" not in env and
               (env.get("BESLE_STRESS_RECOVERY"), env.get("BESLE_DRM_MASS")) == (recovery, mass),
               (label, "runtime"))
        kernels.add(actual[0])
        modules.add(tuple(sorted((m["name"], m["sha256"]) for m in trace["modules"].values())))
        executables[label] = trace["binary"]["sha256"]
        if not label.startswith("past"):
            kind = "legacy inverse" if recovery == "legacy" else "balanced DGESV"
            method = "transpose" if mass == "solve" else "ordered"
            solves = re.findall(r"DRM mass (\w+) solve, n=(\d+) region=(\d+)", log)
            expected = [] if mass == "inverse" else [(method,"432",str(i)) for i in range(1,11)]
            exigir("Stress recovery: "+kind in log and sorted(solves) == sorted(expected) and
                   log.count("DRM mass ") == len(expected), (label, "methods"))
        for p in (MESH, MATERIAL):
            exigir(normalizar(z.read(prefix+p)) == normalizar((ROOT/p).read_bytes()), (label,p))
        exigir(normalizar(z.read(prefix+"BESLE.nml")) == nml, (label, "input"))
        items = {r["name"]: r for r in trial["vtk"]}
        exigir(len(items) == len(trial["vtk"]) == 200, (label, "steps"))
        folder = prefix+"Results/"
        for i in range(1,201):
            name = f"Results_{i}.vtk"
            exigir(huella(z.read(folder+name)) == items[name]["sha256"], (label, name))
        sources[label] = z, folder, None
    exigir(len(kernels) == len(modules) == 1, "Dispatch or libraries changed between trials")
    strict = {"current-strict", "standard", "legacy-ordered", "balanced-inverse", "balanced-transpose"}
    exigir(all(executables[k] == host["binary"]["sha256"] for k in strict),
           "Different strict executable")
    return dict(host=host, kernel=next(iter(kernels)), modules=next(iter(modules)),
                binaries=executables, flags=builds(z), sha256=fichero(Path(z.filename)))


def compare_precision(past, package, precision, out):
    """Use the historical comparison to locate sites without changing the baseline."""
    xyz, ids, groups = geometry()
    references, sites, stats = {}, [], []
    for system in ("linux","windows"):
        path = precision/system/"exact_MPa.npy"
        info = json.loads((path.parent/"trace.json").read_text())
        exigir(fichero(path) == info["output_sha256"] and
               info["host"]["system"].lower().startswith(system), (system, "reference identity"))
        x = np.load(path, allow_pickle=False)
        exigir(x.shape == (200,1440,6) and np.isfinite(x).all(), "Invalid reference")
        references[system] = x
    for i in range(1,201):
        name = f"Results_{i}.vtk"
        a = vtk(past.read(STOCK+name), 1440, name)
        b = vtk(package.read(PKG+STOCK+name), 1440, name)
        for d in (a,b):
            exigir(np.allclose(d["POINTS"]-d["Disp"], xyz, rtol=0, atol=1.e-15), "P0 geometry")
        old, current = a["Sigma_ij"], b["Sigma_ij"]
        bad = abs(current-old) > 1.e-9 + 1.e-6*abs(old)
        for index, component in sorted({(int(ids[j]),int(c)) for j,c in zip(*np.where(bad))}):
            rows = groups[index]
            j = rows[0]
            exigir(np.all(bad[rows,component]) and all(np.all(y[rows,component] == y[j,component])
                                                       for y in (old,current)), "Inconsistent shared node")
            sites.append(dict(step=i, region=int(j)//144+1, component=component+1,
                              rows=",".join(str(r+1) for r in rows), multiplicity=len(rows),
                              x=xyz[j,0], y=xyz[j,1], z=xyz[j,2],
                              historical_MPa=old[j,component], current_MPa=current[j,component],
                              **{k+"_trace_MPa": v[i-1,j,component] for k,v in references.items()}))
        for system, reference in references.items():
            target = reference[i-1]
            limit = 1.e-9 + 1.e-6*abs(target)
            for label, field in (("historical",old), ("current",current)):
                error = abs(field-target)
                stats.append(dict(step=i, trace=system, package=label, compared=field.size,
                                  max_abs_MPa=error.max(), max_ratio=(error/limit).max(),
                                  over=int((error > limit).sum()), same_rows_over=int((bad & (error > limit)).sum())))
    salida(out/"sites.json", sites)
    totals = []
    for system in references:
        for label in ("historical","current"):
            rows = [r for r in stats if r["trace"] == system and r["package"] == label]
            totals.append(dict(trace=system, package=label, compared=sum(r["compared"] for r in rows),
                               over=sum(r["over"] for r in rows),
                               also_in_package_difference=sum(r["same_rows_over"] for r in rows),
                               max_abs_MPa=max(r["max_abs_MPa"] for r in rows),
                               max_ratio=max(r["max_ratio"] for r in rows)))
    tabla(out/"trace_totals.csv", totals)
    tabla(out/"trace_comparisons.csv", stats)


def across_hosts(a, b, out):
    """Compare the same variant across the two machines, including every VTK field."""
    pairs = []
    reports = {key: record(z, "report.json") for key, z in (("a",a),("b",b))}
    for label in FACTORS:
        prefix = label+"/Results/"
        results = {"a": (a, prefix, None), "b": (b, prefix, None)}
        pair, = check_series(label, results, 1440, 200, out/"across_hosts")
        hashes = [{r["name"]: r["sha256"] for r in report[label]["vtk"]}
                  for report in reports.values()]
        exigir(len(hashes[0]) == 200 and hashes[0].keys() == hashes[1].keys(), label)
        pair["identical_files"] = sum(v == hashes[1][k] for k,v in hashes[0].items())
        pairs.append(pair)
    tabla(out/"across_hosts.csv", pairs)
    return pairs


def run(data, out, precision=None):
    def archive(name):
        path, = data.glob("*-"+name+".zip")
        return ZipFile(path)
    out.mkdir(parents=True, exist_ok=True)
    pairs = []
    with ZipFile(data/"historico.zip") as past, archive("besle-2.1.1-windows-x64") as package:
        nml = past.read("runtime-edit/BESLE-used.nml")
        exigir(package.read(PKG+"runtime-edit/BESLE-used.nml") == nml, "Changed P0 input")
        names = [f"Results_{i}.vtk" for i in range(1,201)]
        previous = {name: huella(past.read(STOCK+name)) for name in names}
        archived = dict(archive_sha256=fichero(data/"historico.zip"),
                        installed=sum(huella(package.read(PKG+STOCK+k)) == h for k,h in previous.items()))
        environment = package.read("dist/environment-windows-installer.txt").decode()
        commit, = re.findall(r"Git commit: ([a-f0-9]{40})", environment)
        for trial in ("a","b"):
            sources = {"historical": (past, STOCK, None), "installed": (package, PKG+STOCK, None)}
            with archive("p0-history-"+trial) as z:
                info = controls(z, normalizar(nml), commit, sources)
                archived[trial] = {
                    key: sum(previous[v["name"]] == v["sha256"] for v in item["vtk"])
                    for key, item in record(z, "report.json").items()
                }
                salida(out/f"{trial}_controls.json", info)
                pairs.extend(check_series(trial, sources, 1440, 200, out))
        salida(out/"identical_to_historical_out_of_200.json", archived)
        with archive("p0-history-a") as a, archive("p0-history-b") as b:
            pairs.extend(across_hosts(a, b, out))
        if precision:
            compare_precision(past, package, precision, out)
    return pairs


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--precision", type=Path)
    args = parser.parse_args()
    checks = run(args.data, args.output, args.precision)
    raise SystemExit(int(any(not c["passed"] for c in checks)))
