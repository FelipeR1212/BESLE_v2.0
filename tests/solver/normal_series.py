"""Field checks for the two 200-step transient profiles and the 50-step General case.

Each comparison uses the original VTK limits. Effect of a change of model or
build is reported separately from matched Linux/Windows checks. No approval
of historical differences is implied.
"""
from argparse import ArgumentParser
from contextlib import ExitStack
from io import BytesIO
import json
from pathlib import Path
import re
from zipfile import ZipFile

import numpy as np

from audit_e945c4c.lectura import comparar, exigir, fichero, huella, normalizar, salida, tabla, vtk
import normal_replay
from p0_precision import MATERIAL, MESH, ROOT

SYSTEMS = ("linux", "windows")
PROFILES = ("balanced-inverse", "balanced-ordered")
P0_SHA = "4ed989dd604aed1c841aa0ecb3630035fc50cdf7"
P0_DATA = {"linux": "83b7732c89704472e62c8df61610b0b8775c8eb97ee121d45b12c9035bd92c5a",
           "windows": "4521e2ae85e5bfe79180239c3ec661f9088f51f66452fbbd028afae326dbf676"}
P0_INPUT = "899db7e15bfb1e33dcb24d37ece0f43dd3e16f24773d9567f4cb99b97b924dcf"
MAIN = "69781c7c5fa98d9e7b0b2819591f5c5d1b123f3cbca327707f7b9f87afe7f62e"
P0 = "c143ecd5f672af126880566c6c7bec944c817bf7a47df520b1351cc44e2124b4"
PREVIOUS = {
    "linux": ("data/17882451845-controlled-linux-2.zip", "balanced-fixed/Results/", "balanced-fixed/BESLE.nml"),
    "windows": ("data/17882067133-phase4-installed-2.zip", "p0-fixed/", "p0-fixed/BESLE-used.nml"),
    "historical": ("data/historico.zip", "runtime-edit/modified-results/", "runtime-edit/BESLE-used.nml")
}


def pair(rows, name, k, a, b):
    c = comparar(a, b)
    item = dict(pair=name, step=k, passed=c["pasa"], total=c["total"], excess=c["excesos"],
                L2=c["L2"], err2=c["suma_error2"], ref2=c["suma_ref2"])
    for field in ("POINTS", "Disp", "Sigma_ij", "Epsilon_ij", "sigma_VM"):
        f = c["campos"][field]
        item[field+"_excess"] = sum(f["excesos"])
        item[field+"_max_abs"] = f["max_abs"]
    rows.append(item)


def save(out, name, rows, steps):
    summary = {}
    for key in sorted({r["pair"] for r in rows}):
        data = [r for r in rows if r["pair"] == key]
        exigir([r["step"] for r in data] == list(range(1, steps+1)), key)
        summary[key] = dict(passed=sum(r["passed"] for r in data), steps=steps,
                            total=sum(r["total"] for r in data), excess=sum(r["excess"] for r in data),
                            max_L2=max(r["L2"] for r in data),
                            **{f: sum(r[f] for r in data) for f in data[0] if f.endswith("_excess")},
                            **{f: max(r[f] for r in data) for f in data[0] if f.endswith("_max_abs")})
    tabla(out/(name+"_steps.csv"), rows)
    salida(out/(name+"_summary.json"), summary)
    return summary


def read_p0(z, system):
    host = json.loads(z.read("host.json"))
    exigir(host["commit"] == P0_SHA and host["system"].lower().startswith(system), system)
    report = json.loads(z.read("report.json"))
    hashes = {}
    for case in PROFILES:
        root = case+"/"
        for path in (MESH, MATERIAL):
            exigir(normalizar(z.read(root+path)) == normalizar((ROOT/path).read_bytes()), case+" "+path)
        exigir(huella(normalizar(z.read(root+"BESLE.nml"))) == P0_INPUT, case+" input")
        info = report[case]
        log = z.read(root+"BESLE.log").decode(errors="replace")
        history = [int(i) for i in re.findall(r"STEP :\s*(\d+)", log)]
        solves = re.findall(r"DRM mass (\w+) solve, n=(\d+) region=(\d+)", log)
        expected = [] if case == PROFILES[0] else [("ordered", "432", str(i)) for i in range(1, 11)]
        exigir(info["completed"] and info["exit"] == 0 and info["rank_traces"] == info["ranks"] == 2
               and info["kernels"] == ["Sandybridge"] and history == list(range(1, 201))
               and "Stress recovery: balanced DGESV" in log and "TOTAL PROCESSING TIME" in log
               and "mean-Z datum" not in log and solves == expected and "MUMPS ERROR" not in log, case)
        hashes[case] = {item["name"]: item for item in info["vtk"]}
        exigir(set(hashes[case]) == {f"Results_{k}.vtk" for k in range(1, 201)}, "P0 files")
    return hashes


def p0_checks(trials, main, p0, out):
    exigir(fichero(main) == MAIN and fichero(p0) == P0, "base volumes")
    predicted = normal_replay.run(p0, main, out/"replay")
    rows, local = [], []
    with ExitStack() as stack:
        base = stack.enter_context(ZipFile(main))
        archive, old, data = {}, {}, {}
        for system, (path, _, cfg) in PREVIOUS.items():
            z = stack.enter_context(ZipFile(BytesIO(base.read(path))))
            exigir(huella(normalizar(z.read(cfg))) == P0_INPUT, (path, cfg))
            old[system] = z
        for system in SYSTEMS:
            path, = trials.glob("*p0-"+system+".zip")
            exigir(fichero(path) == P0_DATA[system], str(path))
            archive[system] = stack.enter_context(ZipFile(path))
            data[system] = read_p0(archive[system], system)
        for k in range(1, 201):
            file = f"Results_{k}.vtk"
            fields = {}
            for os in SYSTEMS:
                for case in PROFILES:
                    raw = archive[os].read(case+"/Results/"+file)
                    fields[os, case] = vtk(raw, 1440, file, data[os][case][file])
                prior = vtk(old[os].read(PREVIOUS[os][1]+file), 1440, file)
                pair(rows, "a2e9bb2-to-corrected-"+os, k, prior, fields[os, PROFILES[1]])
                pair(rows, "inverse-to-ordered-"+os, k, fields[os, PROFILES[0]], fields[os, PROFILES[1]])
                ref = predicted[os][k-1]
                delta = abs(fields[os, PROFILES[0]]["Sigma_ij"]-ref)
                local.append(dict(system=os, step=k, values=int(ref.size), max_abs_MPa=float(delta.max()),
                                  L2=float(np.linalg.norm(delta)/np.linalg.norm(ref)),
                                  excess=int((delta > 1.e-9+1.e-6*abs(ref)).sum())))
            for case in PROFILES:
                pair(rows, "platform-"+case, k, fields["linux", case], fields["windows", case])
            historical = vtk(old["historical"].read(PREVIOUS["historical"][1]+file), 1440, file)
            pair(rows, "f338c96-to-ordered-windows", k, historical, fields["windows", PROFILES[1]])
    tabla(out/"replay_steps.csv", local)
    summary = save(out, "P0", rows, 200)
    stats = {os: dict(total=sum(r["values"] for r in local if r["system"] == os),
                      excess=sum(r["excess"] for r in local if r["system"] == os),
                      max_abs_MPa=max(r["max_abs_MPa"] for r in local if r["system"] == os),
                      max_L2=max(r["L2"] for r in local if r["system"] == os)) for os in SYSTEMS}
    salida(out/"replay_checks.json", stats)
    print("Matched local replay against inverse-mass runs", stats)
    return (all(summary["platform-"+case]["passed"] == 200 for case in PROFILES) and
            all(s["excess"] == 0 and s["max_L2"] <= 1.e-10 for s in stats.values()))


P3_SHA = dict(windows=P0_SHA, linux="c7cc525b1846ca1e07ab88f342a112d5ed6fd45b",
              old="a2e9bb2ba88b58d1c51c426d7bb7e113a356bfde")
P3_DATA = {"linux": "f56ae3694d90127a32b0e7fd05a8aee1d5be8b64f3ce3cebaf56f272db97453e",
           "windows": "9e79b9fe1f348169f4383a8f4382f30ba0c329694d5a1320b0d147774ee4056d"}
P3_INPUTS = ("BESLE.nml", "Mesh/General/Meshes/DAT/Input_data.dat",
             "Mesh/General/BCs/BCs_DAT/BCs_1.dat", "Mesh/General/BCs/BCs_DAT/BCs_2.dat",
             "Material/Data/Others/Composite/List_Mat.dat", "Material/Data/Others/Composite/Mat_0.dat",
             "Material/Data/Others/Composite/Mat_1.dat")


def read_p3(z, key):
    env = normalizar(z.read("environment.txt")).decode(errors="replace").splitlines()
    log = normalizar(z.read("BESLE.log")).decode(errors="replace")
    steps = list(range(1, 51))
    series = json.loads(z.read("steps.json"))
    residual = re.findall(r"FRONT residual (\d+)\s+(\S+)\s+(\S+)", log)
    exigir({"commit="+P3_SHA[key], "solver=frontal", "front_threads=3", "OPENBLAS_CORETYPE=Sandybridge",
            "MPI processes=8"}.issubset(env) and "Active MPI processes: 8" in log and
           b"PASS: P3 inputs" in z.read("inputs.log") and "TOTAL PROCESSING TIME" in log and
           "Stress recovery: balanced DGESV" in log and "mean-Z datum" not in log and
           "FRONT verified right-hand sides: 50" in log and "MUMPS ERROR" not in log and
           log.count("FRONT factorized order and peak front bytes 77760 ") == 1 and
           [int(n) for n in re.findall(r"STEP :\s*(\d+)", log)] == steps and
           [int(n) for n in re.findall(r"Frontal verified load (\d+)", log)] == steps and
           [int(n) for n, _, _ in residual] == steps and
           [r["step"] for r in series] == steps, key+" P3 log")
    for info, (_, val, high) in zip(series, residual):
        exigir(info["solver"] == "frontal" and 0 <= info["backward_error"] == float(val) <= 1.e-10 and
               np.isfinite(float(high)), key+" residual")
    exigir(sorted(f for f in z.namelist() if f.endswith(".vtk")) ==
           sorted(f"Results/Results_{k}.vtk" for k in steps), "P3 files")
    return series


def p3_checks(trials, main, out):
    exigir(fichero(main) == MAIN, "candidate volume")
    out.mkdir(parents=True)
    rows, records = [], {}
    with ExitStack() as stack:
        base = stack.enter_context(ZipFile(main))
        old = normal_replay.P3["windows"][0]
        files = {"old": stack.enter_context(ZipFile(BytesIO(base.read(old))))}
        for system in SYSTEMS:
            path, = trials.glob("*p3-"+system+".zip")
            exigir(fichero(path) == P3_DATA[system], str(path))
            files[system] = stack.enter_context(ZipFile(path))
            records[system] = dict(sha256=P3_DATA[system], commit=P3_SHA[system])
        records["old"] = dict(sha256=huella(base.read(old)), commit=P3_SHA["old"])
        series = {}
        for os, z in files.items():
            series[os] = read_p3(z, os)
            records[os]["max_backward_error"] = max(s["backward_error"] for s in series[os])
            records[os]["inputs"] = {n: huella(normalizar(z.read(n))) for n in P3_INPUTS}
            exigir(records[os]["inputs"] == records["old"]["inputs"], os+" P3 inputs")
        salida(out/"runs.json", records)
        for k in range(1, 51):
            name = f"Results_{k}.vtk"
            data = {os: vtk(z.read("Results/"+name), 25920, name, series[os][k-1])
                    for os, z in files.items()}
            pair(rows, "platform", k, data["linux"], data["windows"])
            pair(rows, "a2e9bb2-to-corrected-windows", k, data["old"], data["windows"])
    return save(out, "P3", rows, 50)["platform"]["passed"] == 50


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("trials", type=Path, help="directory with the Actions archives for P0 and P3")
    parser.add_argument("main", type=Path, help="main candidate evidence volume")
    parser.add_argument("p0", type=Path, help="P0 evidence volume")
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    p0_passed = p0_checks(args.trials, args.main, args.p0, args.out/"series")
    p3_passed = p3_checks(args.trials, args.main, args.out/"general")
    print("P0 platform and replay checks, P3 platform check", p0_passed, p3_passed)
    if not (p0_passed and p3_passed):
        raise SystemExit("Check per-step numerical differences")
