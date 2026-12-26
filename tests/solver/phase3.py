"""Exercise the same phase 3 inputs on Linux and installed Windows.

Run from the checkout root. Linux runs the large model separately with
run-p3.sh. Windows uses only the generated CMDs, with a clean environment.
Keep historical guide results and automatic dispatch separate.
"""
import argparse
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
from tempfile import TemporaryDirectory
import time
import traceback

from check_p3 import check as verify_p3
from installed_dispatch import half_input
from installed_general import execute, general, normalized
from regression import FACES, inputs, metrics
from runtime_inventory import identity, inventory


def prepare(folder, case, ranks):
    if case in FACES:
        inputs(folder, case, ranks)
    elif case.startswith("half-"):
        original = (folder/"BESLE.nml").read_text()
        half = half_input(original, ranks)
        if half.count("time_steps = 200") != 1:
            raise ValueError("Unexpected transient step count")
        (folder/"BESLE.nml").write_text(half.replace("time_steps = 200", "time_steps = 1"))
    else:
        raise ValueError(case)


def check_case(folder, case, ranks, installed, host, info):
    log = (folder/"BESLE.log").read_text(encoding="utf-16" if installed else "utf-8")
    params = (folder/"Results/run_parameters.txt").read_text()
    kernels = sorted(set(re.findall(r"\bCore:\s*([A-Za-z][A-Za-z0-9_-]+)", log)))
    expected = "automatic" if case == "half-auto" else "Sandybridge"
    info.update(kernels=kernels, requested=expected, nml=identity(folder/"BESLE.nml"))
    if (len(kernels) != 1 or (expected != "automatic" and kernels != [expected]) or
            f"Active MPI processes: {ranks}\n" not in params or
            f"OPENBLAS_CORETYPE: {expected}\n" not in params or
            "TOTAL PROCESSING TIME" not in log or "MUMPS ERROR" in log or "BESLE ABORTED" in log):
        raise ValueError("Incomplete run or incorrect numerical profile")
    if installed:
        if info["nml"]["sha256"] != identity(folder/"BESLE-used.nml")["sha256"]:
            raise ValueError("Input archive mismatch")
        profile = json.loads((folder/"Results/numerical-profile.json").read_text())
        blas, = [d for d in host["packaged_dlls"] if d["name"].lower() == "libopenblas.dll"]
        mode = {"P3":"StaticFront", "half-auto":"Standard"}.get(case, "Reproducible")
        if (profile["profile"] != mode or profile["mpi_processes"] != ranks or
                profile["observed_kernels"] != kernels or profile["frontal_lu"] != (case == "P3") or
                profile["openblas_sha256"].lower() != blas["sha256"] or
                profile["executable_sha256"].lower() != host["binary"]["sha256"] or
                "Run completed successfully." not in (folder/"console.log").read_text(errors="replace")):
            raise ValueError("Wrong installed executable, kernel or solver")
    if case == "P3":
        if "FRONT order loads threads 77760 50 3" not in log:
            raise ValueError("Missing 50-load frontal solve")
        (folder/"BESLE.log").rename(folder/"BESLE.utf16.log")
        (folder/"BESLE.log").write_text(log, encoding="utf-8")
        verify_p3(folder, ranks)
    elif case in FACES:
        info["metrics"] = result = metrics(case, folder, ranks, installed)
        if case.startswith("P2") and result["area_reference"]["status"] != "passed":
            raise ValueError("Face area or clamp check failed")
    else:
        # A configured one-step run writes Results.vtk. Results_1.vtk
        # is used when Quick limits a multi-step configuration.
        load = re.search(r"\bBOX_FACE_2\s*=\s*([^,]+)", params)
        if (not re.search(r"\bTIME_STEPS\s*=\s*1\s*,", params) or
                not load or float(load[1].replace("D","E")) != 5.e7 or "Steps scheduled: 1\n" not in params or
                {f.name for f in (folder/"Results").glob("*.vtk")} != {"Results.vtk"}):
            raise ValueError("Wrong diagnostic load or step count")
        regions = re.findall(r"DRM mass ordered solve, n=432 region=(\d+)", log)
        if (sorted(map(int, regions)) != list(range(1,11)) or log.count("DRM mass ") != 10 or
                "Stress recovery: balanced DGESV" not in log or
                (installed and (profile["drm_ordered_solves"] != 10 or profile["drm_mass_solves"] != 10))):
            raise ValueError("Half load must use ordered mass and balanced recovery in both profiles")
        info["vtk"] = identity(folder/"Results/Results.vtk")
        info["metrics"] = metrics(case, folder, ranks, installed)


def run(ranks, app, output):
    installed = app is not None
    output.mkdir(parents=True, exist_ok=True)
    env = {k:v for k,v in os.environ.items() if not k.upper().startswith(
           ("BESLE_", "OPENBLAS_", "OMP_", "MKL_", "GOTO_", "GFORTRAN_"))}
    if installed:
        env.pop("MSMPI_PROGRESS_SPIN_LIMIT", None)
        exe = app/"BESLE.exe"
        system = Path(env["SYSTEMROOT"])/"System32"
        ps = system/"WindowsPowerShell/v1.0"
        env["PATH"] = os.pathsep.join(map(str, (system, system.parent, system/"Wbem", ps)))
        create = [ps/"powershell.exe", "-NoProfile", "-ExecutionPolicy", "Bypass", "-File",
                  app/"run-besle.ps1", "-Mode", "Create", "-NoPause", "-OutputRoot"]
        cmd = [system/"cmd.exe", "/d", "/c"]
    else:
        exe = Path("build/bin/BESLE").resolve()
        env.update(OPENBLAS_VERBOSE="2", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
                   MKL_NUM_THREADS="1", GOTO_NUM_THREADS="1", OMPI_MCA_rmaps_base_oversubscribe="1")
    report = dict(ranks=ranks, host=inventory(exe, installed), cases={}, errors={})
    if installed:
        report["generator"] = identity(app/"BESLE-General.exe")
        report["launcher"] = identity(app/"run-besle.ps1")
    cases = FACES + ("half-auto", "half-fixed") + (("P3",) if installed else ())
    for case in cases:
        dest = output/case
        dest.mkdir()
        row = report["cases"][case] = dict(status="incomplete")
        start = time.monotonic()
        print("Phase 3", case, ranks, flush=True)
        try:
            with TemporaryDirectory(prefix="phase3-") as tmp:
                base = Path(tmp)
                child = env.copy()
                if installed:
                    execute(create+[base/"runs"], base, child, dest/"create.log", 90)
                    project, = (base/"runs").iterdir()
                    helper = {"P3":"run-static-front.cmd",
                              "half-auto":"run-this-simulation.cmd"}.get(case,"run-reproducible.cmd")
                    row["command"] = helper
                    shutil.copyfile(project/helper, dest/helper)
                    if case == "P3":
                        row["inputs"] = general(project, dest, child, cmd)
                        nml = project/"BESLE.nml"
                        nml.write_text(nml.read_text().replace("mpi_processes = 8", f"mpi_processes = {ranks}"))
                        row["inputs"]["BESLE.nml"] = normalized(nml)
                    else:
                        prepare(project, case, ranks)
                    try:
                        execute(cmd+[helper], project, child, dest/"console.log", 4500 if case=="P3" else 240)
                    finally:
                        for name in ("BESLE.nml", "BESLE-used.nml", "BESLE.log"):
                            if (project/name).is_file():
                                shutil.copyfile(project/name, dest/name)
                        if (project/"Results").is_dir():
                            shutil.copytree(project/"Results", dest/"Results")
                else:
                    if case != "half-auto":
                        child["OPENBLAS_CORETYPE"] = "Sandybridge"
                    for name in ("BESLE.nml", "Mesh/Box/Transient.dat", "Material/Data/Isotropic/Material_9.dat"):
                        (dest/name).parent.mkdir(parents=True, exist_ok=True)
                        shutil.copyfile(Path("BESLE_ROOT")/name, dest/name)
                    for name in ("Results", "OOC"):
                        (dest/name).mkdir()
                    prepare(dest, case, ranks)
                    with (dest/"BESLE.log").open("wb") as log:
                        subprocess.run(["mpiexec", "-n", str(ranks), exe], cwd=dest,
                                       env=child, stdout=log, stderr=subprocess.STDOUT, check=True, timeout=240)
                check_case(dest, case, ranks, installed, report["host"], row)
                row["status"] = "passed"
        except Exception as exc:
            row["status"] = "failed"
            report["errors"][case] = str(exc)
            traceback.print_exc()
        finally:
            row["seconds"] = time.monotonic()-start
            (output/"summary.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
            print(case, row["status"], row["seconds"], flush=True)
    if report["errors"] or report["host"]["binary"] != identity(exe):
        raise ValueError("Incomplete phase 3 validation. See summary.json")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ranks", type=int, choices=(2,4,8))
    parser.add_argument("--app", type=Path)
    parser.add_argument("--output", type=Path, default=Path("validation/phase3"))
    args = parser.parse_args()
    run(args.ranks, args.app, args.output)
