"""Paired checks of the installed half-load case on one Windows host."""
import json
import os
from pathlib import Path
import re
from shutil import copyfile, copytree

from acceptance import compare, trial_pairs
from runtime_inventory import case_record, identity, inventory


def half_input(text, ranks):
    if text.count("mpi_processes = 2") != 1 or text.count("1.0000000000000000d8") != 1:
        raise ValueError("Unexpected reference defaults for the half-load test")
    return (text.replace("mpi_processes = 2", f"mpi_processes = {ranks}")
            .replace("1.0000000000000000d8", "5.0000000000000000d7"))


def verify_run(dest, ranks, env):
    info = case_record(dest, ranks, True, env)
    config = dest / "BESLE.nml"
    actual = (dest / "Results/run_parameters.txt").read_text()
    requested = env.get("OPENBLAS_CORETYPE", "automatic")
    cores = info["observed_kernels"]
    load = re.search(r"\bBOX_FACE_2\s*=\s*([^,]+)", actual)
    if (len(cores) != 1 or (requested != "automatic" and cores != [requested]) or
            not load or float(load[1].replace("D", "E")) != 5.e7 or
            f"Active MPI processes: {ranks}\n" not in actual or
            f"OPENBLAS_CORETYPE: {requested}\n" not in actual or
            "Steps scheduled: 1\n" not in actual or
            config.read_bytes() != (dest / "BESLE-used.nml").read_bytes() or
            {p.name for p in (dest / "Results").glob("*.vtk")} != {"Results_1.vtk"}):
        raise ValueError(f"Invalid half-load configuration or output in {dest}")
    profile = json.loads((dest / "Results/numerical-profile.json").read_text())
    if (profile["profile"] != "Standard" or profile["stress_recovery"] != "balanced" or
            profile["drm_mass_solves"] != 10 or profile["drm_ordered_solves"] != 10):
        raise ValueError(f"Missing standard regional solves in {dest}")
    info["vtk"] = identity(dest / "Results/Results_1.vtk")
    return info


def check(app, temp, evidence, environment, run):
    output = evidence / "half-load"
    output.mkdir()
    system = Path(os.environ["SYSTEMROOT"]) / "System32"
    ps = system / "WindowsPowerShell/v1.0/powershell.exe"
    launcher = [ps, "-NoProfile", "-ExecutionPolicy", "Bypass", "-File", app / "run-besle.ps1", "-NoPause"]
    default = (app / "BESLE.nml").read_text()
    exe = app / "BESLE.exe"
    report = dict(host=inventory(exe, True), cases={}, comparisons={})
    for ranks in (2, 4, 8):
        for mode in ("auto", "fixed"):
            key = f"{mode}-{ranks}"
            dst = output / key
            dst.mkdir()
            env = environment.copy()
            env.update(OPENBLAS_VERBOSE="2", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
                       MKL_NUM_THREADS="1", GOTO_NUM_THREADS="1")
            env.pop("OPENBLAS_CORETYPE", None)
            if mode == "fixed":
                env["OPENBLAS_CORETYPE"] = "Sandybridge"
            root = temp / ("half-" + key)
            run(launcher + ["-Mode", "Create", "-OutputRoot", root], temp, env, dst / "create.log")
            project, = root.iterdir()
            (project / "BESLE.nml").write_text(half_input(default, ranks), encoding="ascii")
            run(launcher + ["-Mode", "Quick", "-ProjectPath", project], temp, env, dst / "console.log")
            for name in ("BESLE.log", "BESLE.nml", "BESLE-used.nml"):
                copyfile(project / name, dst / name)
            copytree(project / "Results", dst / "Results")
            report["cases"][key] = verify_run(dst, ranks, env)
    if report["host"]["binary"] != identity(exe):
        raise ValueError("Executable changed during the paired runs")
    for left, right in trial_pairs():
        result = compare(output / left / "Results", output / right / "Results", 1)
        if not result.get("tokens") or result.get("structural_errors"):
            raise ValueError(f"Missing or malformed VTK result for {left} vs {right}")
        report["comparisons"][left + "/" + right] = result
        if result["status"] != "passed":
            print(f"::warning::Half-load {left} vs {right} failed. Check the numerical review.")
    (output / "summary.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
