"""Audit BESLE 2.1.1 a2e9bb2 installed results without rerunning simulations.

Python 3.12 + NumPy:
  python tests/solver/candidate_matrix.py actions/ f338c96-package.zip new-output/

The first directory contains <artifact-id>-<name>.zip for a single installation
(besle-2.1.1-windows-x64, phase3-windows-N, phase4-installed-N, controlled-linux-N,
general-linux[-2|-4], replay-{Linux,Windows}-N). Only complete replay archives
belong there. For the independent 8-rank Reproducible replay, explicitly select
--fixed-eight and provide replay-fixed-Windows-8. Other rows do not change.

A completed audit is not release approval. Retain the historical, absolute Z,
and P2 checks alongside the pointwise and L2 comparisons in both profiles.
"""
from argparse import ArgumentParser
from contextlib import ExitStack, redirect_stdout
import io
import json
import math
from pathlib import Path
import re
from tempfile import TemporaryDirectory
from zipfile import ZipFile

import numpy as np

from audit_e945c4c.lectura import comparar, exigir, fichero, huella, normalizar, salida, tabla, vtk
from installed_p0 import BUILD, ENGINE, LAUNCHER, RANKS, SETUP, SOURCE, config
from profile_matrix import record
from regression import BIG, CASES, FACES, HERE, RAMP, metrics

HISTORY = "09d528ac78dd52a4a51d3615c60c51a0cfb21ae05b8e711a6e89378de015fd80"
PRIOR = "f338c966fc9357b2915934f80e24dcbf901d646a"
REPLAY = "683759172f9074c085dfa28eff61435bd677726a"
WINDOWS8 = "74f6feeceba1f6e7dd540a892d71a8dae9a67c08"
FIXED8 = "fabafd6bb9212e95a26d322f822b6f1771c52640"
QUICK, EDIT = "P0-Quick", "P0-edited"
GRID = (QUICK, EDIT, *FACES, "P3", *CASES, BIG, RAMP)
STEPS = {QUICK: 1, EDIT: 200, "P3": 50, RAMP: 50, "transient3": 3}
POINTS = {QUICK: 1440, EDIT: 1440, "P3": 25920, RAMP: 1152, BIG: 5760,
          "transient3": 1440, "multireg_tension": 2700, "cavity_tension": 2256}
PKG = "packaging-tests/"
PINS = dict(commit=BUILD, binary=ENGINE.upper(), launcher=LAUNCHER.upper(), installer=SETUP.upper())


def decode(raw):
    return raw.decode("utf-16" if raw.startswith(b"\xff\xfe") else "utf-8-sig", errors="replace")


def names(case):
    return (["Results.vtk"] if case not in STEPS else
            [f"Results_{i}.vtk" for i in range(1, STEPS[case]+1)])


def check_log(text, effective, n, count):
    for s in (text, effective):
        exigir(re.findall(r"Active MPI processes:\s*(\d+)", s) == [str(n)] and
               re.findall(r"Steps scheduled:\s*(\d+)", s) == [str(count)], "ranks or steps")
    exigir([int(i) for i in re.findall(r"STEP :\s*(\d+)", text)] == list(range(1, count+1)) and
           "TOTAL PROCESSING TIME" in text and
           not any(s in text for s in ("BESLE ABORTED", "MUMPS ERROR", "Message truncated")), "solver log")


def check_error(data, log, console, n):
    exigir(data["ranks"] == n and data["binary"].lower() == ENGINE and data["check_passed"] is True and
           data["solver_success"] is False and data["false_success"] is False and data["vtk"] == 0 and
           data["exit"] != 0 and data["infog1"] == -90, "MUMPS metadata")
    for text in (log, console):
        hit = re.search(r"MUMPS ERROR [^\n]*INFOG\(1\)\s*=\s*-90\b", text)
        exigir(hit and "BESLE ABORTED" in text[hit.end():] and
               not re.search(r"COMPLETED!|TOTAL PROCESSING TIME|Run completed successfully",
                             text[hit.end():], re.I), "MUMPS error or false success")
    exigir("The simulation failed" in console and "BESLE.log" in console and
           f"MPI exited with code {data['exit']}." in console, "launcher status")


def negative(z, n):
    base = "error-path/"
    data = record(z, base+"negative.json")
    log, console, nml, effective = [z.read(base+name) for name in
                                   ("BESLE.log", "console.log", "BESLE.nml", "run_parameters.txt")]
    check_error(data, decode(log), decode(console), n)
    exigir(not any(x.startswith(base) and x.endswith(".vtk") for x in z.namelist()) and
           nml == z.read(base+"BESLE-used.nml") and
           re.findall(r"Active MPI processes:\s*(\d+)", decode(effective)) == [str(n)], "negative case")
    return dict(archive=Path(z.filename).name, log_sha256=huella(log), console_sha256=huella(console),
                effective_sha256=huella(effective), nml_sha256=huella(nml), **data)


def check_profile(profile, case, n, fixed=False):
    mode = {"P3": "StaticFront", RAMP: "Reproducible"}.get(case, "Standard")
    if fixed:
        exigir(case in (QUICK, EDIT) and n == 8 and profile["observed_kernels"] == ["Sandybridge"],
               "unexpected fixed control")
        mode = "Reproducible"
        if case == EDIT and n > profile["local_cpus"]:
            exigir(profile["transient_single_block"] and profile["transient_reuses"] == 199,
                   "missing fixed-profile factorization reuse")
    exigir(profile["profile"] == mode and profile["mpi_processes"] == n and
           profile["executable_sha256"].lower() == ENGINE, (case, n, "installed profile"))
    if case in (QUICK, EDIT, BIG):
        exigir(profile["drm_ordered_solves"] == profile["drm_mass_solves"] == 10 and
               profile["stress_recovery"] == "balanced", (case, "numerical method"))


def inspect(z, base, case, n, windows, fixed=False):
    results = base + "Results/"
    nml, log, effective = [z.read(p) for p in (base+"BESLE.nml", base+"BESLE.log", results+"run_parameters.txt")]
    check_log(decode(log), decode(effective), n, len(names(case)))
    exigir(re.findall(rb"(?im)^\s*mpi_processes\s*=\s*(\d+)", nml) == [str(n).encode()], "namelist ranks")
    if case in (QUICK, EDIT):
        exigir(normalizar(nml).decode() == config((SOURCE / "BESLE.nml").read_text(), n, case == QUICK),
               "P0 default or load edit")
        load = re.search(r"\bBOX_FACE_2\s*=\s*([^,]+)", decode(effective))
        exigir(load and float(load[1].replace("D", "E")) == (1.e8 if case == QUICK else 5.e7) and
               re.search(r"\bTIME_STEPS\s*=\s*200\b", decode(effective)), (case, "effective load"))
    elif case in CASES + FACES + ("P3",):
        folder = HERE / ("reference" if case in CASES else "config")
        template = normalizar((folder / (case+".nml")).read_bytes())
        expected = re.sub(rb"mpi_processes = \d+", f"mpi_processes = {n}".encode(), template)
        exigir(normalizar(nml) == expected, (case, n, "unexpected fixture"))
    mode = ""
    if windows:
        exigir(nml == z.read(base+"BESLE-used.nml"), (case, n, "archived configuration"))
        profile = record(z, results+"numerical-profile.json")
        check_profile(profile, case, n, fixed)
        mode = profile["profile"]
    found = [f[len(results):] for f in z.namelist() if f.startswith(results) and f.endswith(".vtk")]
    exigir(sorted(found) == sorted(names(case)), (case, n, "VTK set"))
    return dict(archive=Path(z.filename).name, folder=base, mode=mode, nml_sha256=huella(nml),
                input_lf_sha256=huella(normalizar(nml)), effective_sha256=huella(effective),
                log_sha256=huella(log), kernels=sorted(set(re.findall(r"\bCore:\s*([\w-]+)", decode(log)))))


def recompute(z, base, case, n, windows):
    # Reuse the installed suite's physical checks. Copy only known filenames.
    with TemporaryDirectory() as temp:
        folder = Path(temp) / case
        (folder / "Results").mkdir(parents=True)
        for f in (["BESLE.nml", "BESLE.log", "Results/run_parameters.txt"] +
                  (["BESLE-used.nml"] if windows else []) + ["Results/"+p for p in names(case)]):
            (folder / f).write_bytes(z.read(base+f))
        with redirect_stdout(io.StringIO()):
            return metrics(case, folder, n, windows)


def manifest(z, base, case):
    if case == "P3":
        items = record(z, base+"steps.json")
        exigir([row["step"] for row in items] == list(range(1, 51)) and
               all(row["solver"] == "frontal" and 0 <= row["backward_error"] < math.inf for row in items),
               "General manifest")
        return items
    if case in (QUICK, EDIT):
        items = record(z, base+"files.json")
        exigir([row["name"] for row in items] == names(case), "P0 manifest")
        return items
    return [None] * len(names(case))


def diagnostics(case, data):
    """Keep the original printed quantities separate from the physical face and Z check."""
    u, x = data["Disp"], data["POINTS"]
    if case.startswith("static_shear"):
        stress = float(data["Sigma_ij"][:, 5].mean())
        strain = float(data["Epsilon_ij"][:, 5].mean())
        return dict(samples=len(x), sigma12_MPa=stress, epsilon12=strain,
                    stress_relative_error=abs(stress/(210./2.6)-1),
                    strain_relative_error=abs(strain/0.0005-1),
                    z_mean_m=float(u[:, 2].mean()), z_span_m=float(np.ptp(u[:, 2])))
    if case in ("static_tension", "static_tension_disp", "static_noflags", "static_qs_nosteps", "P2A", "P2B"):
        length = 0.01 if case in ("P2A", "P2B") else 1.
        initial = np.abs(x[:, 0]-u[:, 0]-length) < (1.e-10 if length == 0.01 else 1.e-6)
        # The Linux tension script uses the deformed maximum. Applying this
        # mask to P2 is a sensitivity check only. P2 has no supplied script.
        selected = np.abs(x[:, 0]-x[:, 0].max()) < 1.e-6
        exigir(initial.sum() == 144, (case, "incomplete initial face"))
        row = dict(initial_samples=int(initial.sum()), deformed_samples=int(selected.sum()),
                   same_samples=bool(np.array_equal(initial, selected)),
                   initial_ux_m=float(u[initial, 0].mean()), deformed_ux_m=float(u[selected, 0].mean()))
        if case == "static_tension_disp":
            row["max_prescribed_error_m"] = float(np.abs(u[initial, 0]-1/2100).max())
        return row
    return {}


def shear_components(fields, check):
    """Diagnostic on copies only. Preserve every original exceedance."""
    centered = []
    for data in fields:
        copy = {key: arr.copy() for key, arr in data.items()}
        z0 = data["Disp"][:, 2].mean()
        for key in ("POINTS", "Disp"):
            copy[key][:, 2] -= z0
        centered.append(copy)
    diagnostic = comparar(*centered)
    return dict(centered_violations=diagnostic["excesos"], centered_relative_l2=diagnostic["L2"],
                original_counts={k: v["excesos"] for k, v in check["campos"].items()})


def compare_series(case, n, left, right, steps, historical, past, detail):
    manifests = [manifest(z, base, case) for z, base in (left, right)]
    rows = []
    filenames = names(case)
    for i, name in enumerate(filenames):
        fields, hashes = [], []
        for (z, base), items in zip((left, right), manifests):
            raw = z.read(base+"Results/"+name)
            fields.append(vtk(raw, POINTS.get(case, 576), name, items[i]))
            hashes.append(huella(raw))
        row = dict(case=case, ranks=n, step=i+1, linux_sha256=hashes[0], windows_sha256=hashes[1])
        check = comparar(*fields)
        if case.startswith("static_shear"):
            detail["shear"] = shear_components(fields, check)
        if len(filenames) == 1:
            for os, field in zip(("linux", "windows"), fields):
                detail[os]["diagnostics"] = diagnostics(case, field)
        rows.append(dict(**row, passed=check["pasa"], violations=check["excesos"], relative_l2=check["L2"],
                         values=check["total"], **{key: sum(f["excesos"]) for key, f in check["campos"].items()}))
        if case in (QUICK, EDIT):
            folder = "installed-results/" if case == QUICK else "runtime-edit/modified-results/"
            raw = past.read(PKG+folder+name)
            old = vtk(raw, 1440, name)
            for platform, field in zip(("Linux", "Windows"), fields):
                delta = comparar(old, field)
                historical.append(dict(**row, reference=PRIOR, old_sha256=huella(raw), platform=platform,
                                       passed=delta["pasa"], violations=delta["excesos"], relative_l2=delta["L2"]))
    steps.extend(rows)
    return dict(all_fields=all(r["passed"] for r in rows), violations=sum(r["violations"] for r in rows),
                max_relative_l2=max(r["relative_l2"] for r in rows), values=sum(r["values"] for r in rows))


def check_inputs(case, left, right):
    data = {
        QUICK: ("Transient.dat", "Material_9.dat"),
        EDIT: ("Transient.dat", "Material_9.dat"),
        BIG: ("Mesh/Box/Bar.dat", "Material/Data/Isotropic/Material_9.dat"),
        RAMP: ("Groups/BCs_1.dat", "Groups/BCs_2.dat", "Mesh/Model.dat", "Material/Test/List_Mat.dat",
               "Material/Test/Mat_0.dat", "Material/Test/Mat_1.dat"),
        "P3": ("Mesh/General/Meshes/DAT/Input_data.dat", "Mesh/General/BCs/BCs_DAT/BCs_1.dat",
               "Mesh/General/BCs/BCs_DAT/BCs_2.dat", "Material/Data/Others/Composite/List_Mat.dat",
               "Material/Data/Others/Composite/Mat_0.dat", "Material/Data/Others/Composite/Mat_1.dat")
    }
    hashes = {}
    for file in data.get(case, ()):
        a, b = [normalizar(z.read(base+file)) for z, base in (left, right)]
        exigir(a == b, (case, file, "data mismatch"))
        hashes[file] = huella(a)
    return hashes


def verify_replay(z, n, windows, expected_binary, fixed=False):
    host = record(z, "host.json")
    exigir(host["product"] == BUILD and host["binary"]["sha256"] == expected_binary and
           host["ranks"] == n, (n, "unmatched build"))
    if fixed:
        exigir(windows and n == 8 and host["commit"] == FIXED8 and host["mode"] == "Reproducible"
               and host["msmpi_progress_spin_limit"] == "16", "wrong fixed replay")
    else:
        exigir(host["commit"] == REPLAY or
               (windows and n == 8 and host["commit"] == WINDOWS8 and host["msmpi_progress_spin_limit"] == "16"),
               (n, "unrecognized replay or missing MS-MPI configuration"))
    if windows:
        stored = record(z, "history.json")
        exigir(host["installer_sha256"] == SETUP and stored["quick"] == record(z, "quick/files.json")[0] and
               stored["config"]["sha256"] == huella(z.read("quick/BESLE.nml")) and
               stored["quick"] != record(z, "edited/files.json")[0], (n, "P0 history"))
    return host["commit"]


def run(data, previous, out, *, fixed_eight=False):
    exigir(fichero(previous) == HISTORY, "unexpected historical installation artifact")
    exigir(not out.exists(), "supply a new output directory")
    matrix, steps, past_rows, negatives, detail, sources = [], [], [], [], {}, {}
    with ExitStack() as stack:
        def archive(key):
            matches = list(data.glob("*-"+key+".zip"))
            exigir(len(matches) == 1, (key, "expected one artifact", len(matches)))
            path, = matches
            exigir(path.name.split("-")[0].isdigit(), "missing artifact ID")
            sources[path.name] = fichero(path)
            z = stack.enter_context(ZipFile(path))
            exigir(len(set(z.namelist())) == len(z.namelist()), "duplicate ZIP entries")
            return z

        past = stack.enter_context(ZipFile(previous))
        package = archive("besle-2.1.1-windows-x64")
        ref = PKG+"reference/"
        summary, runtime = record(package, ref+"summary.json"), record(package, ref+"runtime.json")
        exigir(huella(package.read("dist/BESLE-2.1.1-Windows-x64-Setup.exe")) == SETUP and
               runtime["host"]["commit"] == BUILD and runtime["host"]["binary"]["sha256"] ==
               summary["binary_sha256"] == ENGINE and not summary["errors"], "installation identity")
        exigir(PRIOR.encode() in past.read("dist/environment-windows-installer.txt") and
               past.read(PKG+"runtime-edit/BESLE-used.nml") == package.read(PKG+"runtime-edit/BESLE-used.nml"),
               "historical P0 input")
        revisions, binaries = set(), set()
        for n in RANKS:
            fixed = fixed_eight and n == 8
            win = archive("replay-fixed-Windows-8" if fixed else f"replay-Windows-{n}")
            lin = archive(f"replay-Linux-{n}")
            w4, l4 = [archive(f"{key}-{n}") for key in ("phase4-installed", "controlled-linux")]
            w3 = archive(f"phase3-windows-{n}")
            l3 = archive("general-linux"+("" if n == 8 else "-"+str(n)))
            binary = record(l4, "host.json")["binary"]["sha256"]
            binaries.add(binary)
            exigir(record(w4, "phase3.json") == record(w3, "phase3.json") == PINS and
                   record(w4, "host.json")["binary"]["sha256"] == ENGINE and
                   record(w3, "summary.json")["host"]["binary"]["sha256"] == ENGINE and
                   record(l4, "host.json")["commit"] == BUILD and
                   f"commit={BUILD}\n".encode() in l3.read("environment.txt") and
                   decode(l3.read("binaries.sha256")).split()[0] == binary, "mixed phase identities")
            revisions.add(verify_replay(win, n, True, ENGINE, fixed))
            revisions.add(verify_replay(lin, n, False, binary))
            negatives.append(negative(w4, n))
            for case in GRID:
                label = f"n{n}/{case}"
                print(label, flush=True)
                if case in (QUICK, EDIT):
                    prefix = "quick/" if case == QUICK else "edited/"
                    left, right = (lin, prefix), (win, prefix)
                elif case == "P3":
                    left, right = (l3, ""), (w3, "P3/")
                elif case in (BIG, RAMP):
                    prefix = ("standard/" if case == BIG else "controlled/")+case+"/"
                    left, right = (l4, prefix), (w4, prefix)
                else:
                    left, right = (lin, "reference/"+case+"/"), (package, ref+label+"/")
                a = inspect(*left, case, n, False)
                b = inspect(*right, case, n, True, fixed and case in (QUICK, EDIT))
                exigir(a["input_lf_sha256"] == b["input_lf_sha256"], (label, "input differs"))
                item = detail[label] = dict(linux=a, windows=b, data_lf_sha256=check_inputs(case, left, right))
                if case not in (QUICK, EDIT, "P3"):
                    for os, pair in (("linux", left), ("windows", right)):
                        measured = recompute(*pair, case, n, os == "windows")
                        item[os]["metrics"] = measured
                        z, base = pair
                        if z is package:
                            saved = summary["cases"][label]
                            actual = runtime["cases"][label]
                            exigir(actual["mpi_processes"] == n and actual["nml"]["sha256"] == b["nml_sha256"]
                                   and actual["effective"]["sha256"] == b["effective_sha256"], (label, "runtime"))
                        else:
                            saved = record(z, base+"metrics.json")
                        exigir(measured["steps"] == saved["steps"] and measured["DOF"] == saved["DOF"] and
                               np.allclose(measured["displacement_l2_m"], saved["displacement_l2_m"],
                                           atol=0., rtol=1.e-13), (label, "saved metrics"))
                checks = compare_series(case, n, left, right, steps, past_rows, past, item)
                row = b.get("metrics", {})
                matrix.append(dict(case=case, ranks=n, steps=len(names(case)), execution=True,
                                   windows_exe=ENGINE, linux_exe=binary, windows_mode=b["mode"],
                                   windows_archive=b["archive"], windows_folder=b["folder"],
                                   windows_log=b["log_sha256"], linux_archive=a["archive"],
                                   linux_folder=a["folder"], linux_log=a["log_sha256"],
                                   p2_historical=row.get("guide_mean_pass", ""),
                                   p2_area=row.get("area_reference", {}).get("status", ""),
                                   shear_mean_z_m=row.get("mean_uz_m", ""),
                                   shear_z_within_limit=(abs(row["mean_uz_m"]) <= 1.e-5
                                                         if "mean_uz_m" in row else ""), **checks))
    exigir(len(binaries) == 1 and len(matrix) == len(GRID)*len(RANKS), "mixed or incomplete")
    output = dict(product=BUILD, replay_revisions=sorted(revisions), history=PRIOR,
                  scope="Diagnostic comparison of complete executions. Not a release decision.",
                  p0_windows_eight="Reproducible" if fixed_eight else "Standard",
                  history_zip=HISTORY, archives=sources, executions=len(matrix),
                  pairs_passed=sum(r["all_fields"] for r in matrix),
                  failed_pairs=[f"n{r['ranks']}/{r['case']}" for r in matrix if not r["all_fields"]],
                  historical_p2_failures=[f"n{r['ranks']}/{r['case']}" for r in matrix if r["p2_historical"] is False],
                  internal_p2_area_passed=sum(r["p2_area"] == "passed" for r in matrix),
                  z_limit_failures=[f"n{r['ranks']}/{r['case']}" for r in matrix if r["shear_z_within_limit"] is False],
                  step_pairs=len(steps), compared_values=sum(r["values"] for r in matrix),
                  negative_checks=len(negatives), limits=dict(atol=1.e-9, rtol=1.e-6, max_l2=1.e-10),
                  history_violations={f"{os}/n{n}/{case}":sum(r["violations"] for r in past_rows
                                      if r["ranks"] == n and r["case"] == case and r["platform"] == os)
                                      for os in ("Linux", "Windows") for n in RANKS for case in (QUICK, EDIT)})
    tabla(out/"matrix.csv", matrix)
    tabla(out/"steps.csv", steps)
    tabla(out/"historical.csv", past_rows)
    tabla(out/"negative.csv", negatives)
    salida(out/"identity.json", detail)
    salida(out/"summary.json", output)
    print("Windows/Linux pairs", output["pairs_passed"], "/", len(matrix), "exceptions", output["failed_pairs"])
    print("MUMPS negative controls", len(negatives), "See separate P2, shear and historical criteria.")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path)
    parser.add_argument("previous", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--fixed-eight", action="store_true")
    args = parser.parse_args()
    run(args.data, args.previous, args.out, fixed_eight=args.fixed_eight)
