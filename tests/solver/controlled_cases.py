"""Collect the three sensitive regression inputs under the reproducible profile.

Keep these separate from the 44 automatic checks and the original shear
fixture. The full-field comparison runs on the stored Linux and Windows VTKs.
"""
import json
import os
import re
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory

from phase4 import ENV, ROOT, exe, mpi, monitor, write
from regression import inputs, metrics, RAMP, BIG


def collect(out, app=None, environment=None, ranks=8, transient_only=False, *, mode="ordered"):
    # The archived e945c4c sweep explicitly requests its old transpose path.
    if mode not in ("ordered", "standard", "transpose"):
        raise ValueError("Unknown mass control")
    standard = mode == "standard"
    method = "transpose" if mode == "transpose" else "ordered"
    if ranks not in (2, 4, 8):
        raise ValueError('Expected 2, 4 or 8 MPI processes')
    windows = app is not None
    if windows != (os.name == "nt"):
        raise ValueError("Expected an installed Windows or direct Linux run")
    env = (environment if windows else ENV).copy()
    for key in ("BESLE_LOCAL_SHARED_CPU", "BESLE_DRM_MASS", "BESLE_STRESS_RECOVERY", "OPENBLAS_CORETYPE"):
        env.pop(key, None)
    if windows:
        system = Path(os.environ["SystemRoot"])/"System32"
        ps = system/"WindowsPowerShell/v1.0/powershell.exe"
        binary = app/"BESLE.exe"
        helper = "run-this-simulation.cmd" if standard else "run-reproducible.cmd"
        command = [system/"cmd.exe", "/d", "/c", helper]
    else:
        if not standard:
            env.update(OPENBLAS_CORETYPE="Sandybridge", BESLE_STRESS_RECOVERY="balanced",
                       BESLE_DRM_MASS="solve" if method == "transpose" else "ordered")
        binary = exe
        command = [mpi, "-n", str(ranks), binary]
    cases = (BIG,) if transient_only else ("static_shear_supported", RAMP, BIG)
    for case in cases:
        print("Regional test", mode, ranks, case, flush=True)
        dest = out/("standard" if standard else "controlled")/case
        dest.mkdir(parents=True)
        with TemporaryDirectory(prefix="BESLE controlled ") as tmp:
            root = Path(tmp)/"Projects"
            if windows:
                subprocess.run([ps, "-NoProfile", "-ExecutionPolicy", "Bypass",
                                "-File", app/"run-besle.ps1", "-Mode", "Create",
                                "-OutputRoot", root, "-NoPause"],
                               env=env, check=True, timeout=90, stdin=subprocess.DEVNULL)
                folder, = root.iterdir()
            else:
                folder = root
                for d in ("Mesh/Box", "Material/Data/Isotropic", "OOC", "Results"):
                    (folder/d).mkdir(parents=True)
                for number in (7, 9):
                    path = f"Material/Data/Isotropic/Material_{number}.dat"
                    shutil.copyfile(ROOT/"BESLE_ROOT"/path, folder/path)
            inputs(folder, case, ranks)
            files = {BIG: ["Mesh/Box/Bar.dat", "Material/Data/Isotropic/Material_9.dat"],
                     RAMP: ["Mesh/Model.dat", "Material/Test/List_Mat.dat", "Material/Test/Mat_0.dat",
                            "Material/Test/Mat_1.dat", "Groups/BCs_1.dat", "Groups/BCs_2.dat"],
                     "static_shear_supported": ["Mesh/Tests/cube.dat", "Material/Data/Isotropic/Material_7.dat"]}
            for path in files[case]:
                (dest/path).parent.mkdir(exist_ok=True, parents=True)
                shutil.copyfile(folder/path, dest/path)
            try:
                trace = monitor(command, folder, env, dest, binary, 540,
                                "console.log" if windows else "BESLE.log")
            finally:
                for name in ("BESLE.nml", "BESLE-used.nml", "BESLE.log", "console.log"):
                    if (folder/name).is_file():
                        shutil.copyfile(folder/name, dest/name)
                if (folder/"Results").exists():
                    shutil.copytree(folder/"Results", dest/"Results")
            log = (dest/"BESLE.log").read_text(encoding="utf-16" if windows else "utf-8", errors="replace")
            expected = "balanced DGESV" if case == BIG or (case == RAMP and not (windows and mode == "transpose")) else "legacy inverse"
            masses = 10 if case == BIG else 0
            validate_mass(log, method, masses)
            kernels = sorted(set(re.findall(r"\bCore:\s*([\w-]+)", log)))
            if (trace["exit"] or "timeout" in trace or len(kernels) != 1 or
                    (not standard and kernels != ["Sandybridge"]) or
                    "Stress recovery: "+expected not in log or "Reuse transient LU factors" in log):
                raise ValueError("Incomplete calculation or unexpected recovery")
            if windows:
                profile = json.loads((dest/"Results/numerical-profile.json").read_text())
                if (profile["drm_mass_solves"] != masses or
                        (method == "ordered" and profile["drm_ordered_solves"] != masses) or
                        profile["profile"] != ("Standard" if standard else "Reproducible") or
                        profile["observed_kernels"] != kernels or
                        profile["executable_sha256"].lower() != trace["binary"]["sha256"]):
                    raise ValueError("Different launcher profile or executable")
            write(dest/"metrics.json", metrics(case, dest, ranks, windows))


def validate_mass(log, method, count):
    solves = re.findall(r"DRM mass (ordered|transpose) solve, n=(\d+) region=(\d+)", log)
    wanted = [(method, "1728", str(i)) for i in range(1, count + 1)]
    if sorted(solves) != sorted(wanted) or log.count("DRM mass ") != count:
        raise ValueError("Unexpected regional mass calculation")


def collect_paired(out, app=None, environment=None, ranks=8):
    """Exercise both public profiles on the same host, executable and bar."""
    from acceptance import compare
    collect(out, app, environment, ranks)
    collect(out, app, environment, ranks, transient_only=True, mode="standard")
    fixed, auto = [out / label / BIG for label in ("controlled", "standard")]
    for name in ("BESLE.nml", "Mesh/Box/Bar.dat", "Material/Data/Isotropic/Material_9.dat"):
        if (fixed / name).read_bytes() != (auto / name).read_bytes():
            raise ValueError("Changed bar input: " + name)
    check = compare(fixed / "Results", auto / "Results", 1)
    write(out / "bar-standard-vs-fixed.json", check)
    if check["status"] != "passed":
        raise ValueError("Standard and reproducible bar fields differ")
