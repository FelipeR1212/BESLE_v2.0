"""Replay the a2e9bb2 Quick -> edit -> CMD sequence against the installed candidate.

Run on a fresh hosted Windows runner only. Linux replays the same loads directly
and fills the 2/4/8 process reference grid. Numerical acceptance is separate.
"""
from argparse import ArgumentParser
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
from tempfile import TemporaryDirectory

from regression import CASES, FACES, inputs, metrics
from runtime_inventory import identity, inventory

BUILD = "a2e9bb2ba88b58d1c51c426d7bb7e113a356bfde"
SETUP = "441358d862bacef8846d1efc587b47b02b79818767e8435d9d0cbe2efcdb2630"
ENGINE = "c434576abb180cb40d294715e4b775732ef543c26cca2f3cee05eb3851940e04"
LAUNCHER = "38923f75a69fe84b3a4b443ae91e1edb365c48f4eefa84b34adcde0eeb7bfa38"
ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "BESLE_ROOT"
RANKS = (2, 4, 8)
DATA = ("Mesh/Box/Transient.dat", "Material/Data/Isotropic/Material_9.dat")


def write(path, info):
    path.write_text(json.dumps(info, indent=2, allow_nan=False) + "\n", encoding="utf8")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def pin(app):
    require(identity(app / "BESLE.exe")["sha256"] == ENGINE and
            identity(app / "run-besle.ps1")["sha256"] == LAUNCHER and
            BUILD in (app / "VERSION").read_text(), "Wrong installed product")


def install():
    require(os.getenv("HOST_KIND") == "github-hosted" and os.getenv("GITHUB_ACTIONS") == "true" and
            os.getenv("GITHUB_REPOSITORY") == "FelipeR1212/BESLE_v2.0", "Use a disposable hosted runner")
    app = Path(os.environ["ProgramFiles"]) / "BESLE/2.1.1"
    setup = ROOT / "package/dist/BESLE-2.1.1-Windows-x64-Setup.exe"
    require(not app.exists() and identity(setup)["sha256"] == SETUP, "Wrong installer or host")
    subprocess.run([setup, "/VERYSILENT", "/SUPPRESSMSGBOXES", "/NORESTART"], check=True, timeout=240)
    pin(app)
    return app


def config(original, n, quick):
    require(n in RANKS and original.count("mpi_processes = 2") == 1 and
            original.count("1.0000000000000000d8") == 1 and "time_steps = 200" in original,
            "Unexpected reference inputs")
    text = original.replace("mpi_processes = 2", f"mpi_processes = {n}")
    return text if quick else text.replace("1.0000000000000000d8", "5.0000000000000000d7")


def validate(folder, n, quick, windows, mode="Standard"):
    steps = 1 if quick else 200
    result = folder / "Results"
    actual = (result / "run_parameters.txt").read_text()
    log = (folder / "BESLE.log").read_text(encoding="utf-16" if windows else "utf8", errors="replace")
    load = re.search(r"\bBOX_FACE_2\s*=\s*([^,]+)", actual)
    require(load and float(load[1].replace("D", "E")) == (1.e8 if quick else 5.e7) and
            re.search(r"\bTIME_STEPS\s*=\s*200\b", actual) and
            f"Active MPI processes: {n}\n" in actual and f"Steps scheduled: {steps}\n" in actual,
            "Incorrect load, MPI processes or scheduled steps")
    require([int(i) for i in re.findall(r"STEP :\s*(\d+)", log)] == list(range(1, steps+1)) and
            "TOTAL PROCESSING TIME" in log and
            not any(s in log for s in ("MUMPS ERROR", "BESLE ABORTED", "Message truncated")),
            "Incomplete P0 log")
    files = [result / f"Results_{i}.vtk" for i in range(1, steps+1)]
    require(set(result.glob("*.vtk")) == set(files), "Incorrect VTK inventory")
    if windows:
        profile = json.loads((result / "numerical-profile.json").read_bytes())
        require(profile["executable_sha256"].lower() == ENGINE and profile["mpi_processes"] == n and
                profile["profile"] == mode and profile["stress_recovery"] == "balanced" and
                profile["drm_ordered_solves"] == profile["drm_mass_solves"] == 10 and
                (folder / "BESLE-used.nml").read_bytes() == (folder / "BESLE.nml").read_bytes(),
                "Wrong executable, parameters or numerical mode")
        if mode == "Reproducible":
            require(profile["observed_kernels"] == ["Sandybridge"], "Expected fixed kernel")
            if n > profile["local_cpus"] and not quick:
                require(profile["transient_single_block"] and profile["transient_reuses"] == steps-1,
                        "Missing shared-CPU solve or transient reuse")
    return [identity(f) for f in files]


def invoke(args, folder, env, log, timeout):
    with log.open("wb") as f:
        with subprocess.Popen(args, cwd=folder, env=env, stdin=subprocess.DEVNULL,
                              stdout=f, stderr=subprocess.STDOUT) as proc:
            try:
                status = proc.wait(timeout=timeout)
            except subprocess.TimeoutExpired:
                # On the disposable runner CMD launches PowerShell and MPI.
                # Stopping CMD alone leaves the project locked during cleanup.
                if os.name == "nt" and proc.poll() is None:
                    kill = Path(os.environ["SystemRoot"]) / "System32/taskkill.exe"
                    subprocess.run([kill, "/PID", str(proc.pid), "/T", "/F"], check=False)
                if proc.poll() is None:
                    proc.kill()
                raise
            if status:
                raise subprocess.CalledProcessError(status, args)


def linux_reference(exe, dest, n, env):
    for case in CASES + FACES:
        print(n, case, flush=True)
        p = dest / "reference" / case
        for folder in ("Results", "OOC", "Mesh/Box", "Material/Data/Isotropic"):
            (p / folder).mkdir(parents=True)
        for name in DATA + ("Mesh/Box/Input_data.dat", "Material/Data/Isotropic/Material_7.dat"):
            shutil.copyfile(SOURCE / name, p / name)
        inputs(p, case, n)
        invoke(["mpiexec", "-n", str(n), exe], p, env, p / "BESLE.log", 540)
        write(p / "metrics.json", metrics(case, p, n, False))
        shutil.rmtree(p / "OOC")


def replay(n, out, temp, env, app, exe, mode):
    original = (SOURCE / "BESLE.nml").read_text()
    if app:
        system = Path(os.environ["SystemRoot"]) / "System32"
        ps = system / "WindowsPowerShell/v1.0"
        env["PATH"] = os.pathsep.join(map(str, [system, system.parent, system / "Wbem", ps]))
        launcher = [ps / "powershell.exe", "-NoProfile", "-ExecutionPolicy", "Bypass",
                    "-File", app / "run-besle.ps1", "-NoPause"]
        invoke(launcher + ["-Mode", "Create", "-OutputRoot", temp / "Projects"],
               temp, env, out / "create.log", 90)
        p, = (temp / "Projects").iterdir()
        require((p / "BESLE.nml").read_text() == original, "Packaged defaults differ from source")
    for quick, name in ((True, "quick"), (False, "edited")):
        print(n, name, flush=True)
        dest = out / name
        dest.mkdir()
        if app:
            helper = "run-reproducible.cmd" if mode == "Reproducible" else "run-this-simulation.cmd"
            args = (launcher + ["-Mode", "Quick", "-NumericalMode", mode, "-ProjectPath", p] if quick
                    else [system / "cmd.exe", "/d", "/c", helper])
        else:
            p = temp / name
            for subdir in ("Mesh/Box", "Material/Data/Isotropic", "OOC", "Results"):
                (p / subdir).mkdir(parents=True)
            for file in DATA:
                shutil.copyfile(SOURCE / file, p / file)
            args = ["mpiexec", "-n", str(n), exe]
            if quick:
                env["BESLE_MAX_STEPS"] = "1"
            else:
                env.pop("BESLE_MAX_STEPS", None)
        (p / "BESLE.nml").write_text(config(original, n, quick), encoding="ascii")
        try:
            # At eight MPI ranks on four virtual CPUs the full Standard run
            # repeatedly factors the matrix. The first two hosts took 11-12 s/step.
            timeout = 3900 if app and n == 8 and not quick and mode == "Standard" else 630
            invoke(args, p, env, dest / "console.log" if app else p / "BESLE.log", timeout)
        finally:
            for file in ("BESLE.log", "BESLE.nml", "BESLE-used.nml", *DATA):
                if (p / file).is_file():
                    shutil.copyfile(p / file, dest / Path(file).name)
            if (p / "Results").exists():
                shutil.copytree(p / "Results", dest / "Results")
        files = validate(dest, n, quick, bool(app), mode)
        write(dest / "files.json", files)
        if quick:
            first = files[0]
        else:
            require(files[0] != first, "Load edit did not change the result")
            if app:
                prior, = (p / "history").iterdir()
                require(identity(prior / "Results/Results_1.vtk") == first and
                        (prior / "BESLE-used.nml").read_bytes() == (out / "quick/BESLE.nml").read_bytes(),
                        "Quick history not preserved")
                write(out / "history.json", dict(quick=first, config=identity(prior / "BESLE-used.nml")))
                pin(app)


def main(n, mode):
    require(os.name == "nt" or mode == "Standard", "NumericalMode is a Windows launcher setting")
    out = ROOT / "validation/replay"
    out.mkdir(parents=True)
    app = install() if os.name == "nt" else None
    exe = app / "BESLE.exe" if app else ROOT / "build/bin/BESLE"
    host = inventory(exe, bool(app))
    host.update(product=BUILD, ranks=n, installer_sha256=SETUP if app else None, mode=mode,
                msmpi_progress_spin_limit=os.getenv("MSMPI_PROGRESS_SPIN_LIMIT") if app else None)
    write(out / "host.json", host)
    env = os.environ.copy()
    for key in ("BESLE_CONFIG_FILE", "BESLE_MAX_STEPS", "OPENBLAS_CORETYPE", "BESLE_DRM_MASS",
                "BESLE_STRESS_RECOVERY", "BESLE_LOCAL_SHARED_CPU"):
        env.pop(key, None)
    env.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
               GOTO_NUM_THREADS="1", OPENBLAS_VERBOSE="2", OMPI_MCA_rmaps_base_oversubscribe="1")
    if not app:
        env["OPENBLAS_CORETYPE"] = "Sandybridge"
    with TemporaryDirectory(prefix="P0 replay ") as tmp:
        replay(n, out, Path(tmp), env, app, exe, mode)
    if not app:
        linux_reference(exe, out, n, env)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("n", type=int, choices=RANKS)
    parser.add_argument("--mode", choices=("Standard", "Reproducible"), default="Standard")
    args = parser.parse_args()
    main(args.n, args.mode)
