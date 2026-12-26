"""Supplement the eight-rank controls using the same installed BESLE program."""
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

from controlled_cases import collect
from installed_profile import digest
from phase4 import ENV, WIN, exe, write
from regression import inputs
from runtime_inventory import inventory

BUILD = "e945c4c1062c01dccfafc5e0026174921086b386"
SETUP = "0a6220af0bf9e9d20009abdb18eb40927d16f657d9fa4889f51a9b6a9951b64b"
ENGINE = "dba4a758bd52a024d31b3308f9ffcd8d0a27e0faed32bf85b1a7cafd813e269d"
LAUNCHER = "762d448bc3a8b5b63aae3c7ecb227358ac3e9d571196922e11a4c5fd4c1a29ff"


def unavailable_scratch(app, ranks, dest, env):
    """Deny file creation only inside one new empty test scratch directory.

    No patching of MUMPS or the launcher. Keep the actual exit status and log.
    The existing inherited permissions are restored in a finally block.
    """
    dest.mkdir()
    with TemporaryDirectory(prefix="BESLE IO test ", dir=os.environ["RUNNER_TEMP"]) as tmp:
        root = Path(tmp) / "runs"
        subprocess.run(["powershell.exe", "-NoProfile", "-ExecutionPolicy", "Bypass",
                        "-File", app / "run-besle.ps1", "-Mode", "Create",
                        "-OutputRoot", root, "-NoPause"], env=env, check=True, timeout=90)
        project, = root.iterdir()
        inputs(project, "P1A", ranks)
        scratch = project / "OOC"
        scratch.mkdir()
        if scratch.is_symlink() or scratch.resolve().parent != project.resolve() or any(scratch.iterdir()):
            raise ValueError("Expected a new, private scratch directory")
        user = subprocess.check_output(["powershell.exe", "-NoProfile", "-Command",
                                        "[Security.Principal.WindowsIdentity]::GetCurrent().User.Value"],
                                       text=True, timeout=30).strip()
        if not re.fullmatch(r"S-1-[0-9-]+", user):
            raise ValueError("Cannot identify test account")
        subprocess.run(["icacls.exe", scratch, "/deny", "*" + user + ":(WD)"], check=True, timeout=30)
        try:
            try:
                (scratch / "test.tmp").touch()
            except PermissionError:
                pass
            else:
                raise ValueError("Scratch folder should reject writes")
            result = subprocess.run(["cmd.exe", "/d", "/c", "run-this-simulation.cmd"], cwd=project,
                                    env=env, stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
                                    stderr=subprocess.STDOUT, timeout=150)
        finally:
            subprocess.run(["icacls.exe", scratch, "/remove:d", "*" + user], check=True, timeout=30)
        (dest / "console.log").write_bytes(result.stdout)
        for f in ("BESLE.nml", "BESLE-used.nml", "BESLE.log", "Results/run_parameters.txt"):
            if (project / f).is_file():
                shutil.copyfile(project / f, dest / Path(f).name)
        console = result.stdout.decode(errors="replace")
        log = (project / "BESLE.log").read_text(encoding="utf-16", errors="replace")
        error = re.search(r"MUMPS ERROR .*INFOG\(1\)\s*=\s*(-\d+)\b", log)
        later = log[error.end():] if error else log
        false_success = ("COMPLETED!" in later or "TOTAL PROCESSING TIME" in later
                         or "Run completed successfully." in console)
        vtk = len(list((project / "Results").glob("*.vtk")))
        ok = bool(result.returncode != 0 and error and not false_success and not vtk
                  and "BESLE ABORTED" in later and "MUMPS ERROR" in console
                  and "The simulation failed" in console and "BESLE.log" in console)
        write(dest / "negative.json", dict(check_passed=ok, solver_success=False if ok else None,
              exit=result.returncode, infog1=int(error[1]) if error else None, vtk=vtk,
              false_success=false_success, ranks=ranks, binary=digest(app / "BESLE.exe")))
        if not ok:
            raise ValueError("Review the MUMPS error-path log and helper status")


def sweep_host(out, first, app=None, env=None):
    # Rotate the starting point across hosts. Repeat it after the other two
    # sizes, keeping the same executable, library, CPU and project inputs.
    order = {2: [2, 4, 8, 2], 4: [4, 8, 2, 4], 8: [8, 2, 4, 8]}[first]
    write(out / "sequence.json", order)
    for i, ranks in enumerate(order, 1):
        collect(out / f"sample-{i}", app, env, ranks, transient_only=True, mode="transpose")


def main(ranks, sweep):
    if ranks not in (2, 4, 8):
        raise ValueError("Expected two, four or eight processes")
    out = Path("validation/paired").resolve()
    out.mkdir(parents=True)
    if not WIN:
        write(out / "host.json", inventory(exe, False))
        if sweep:
            sweep_host(out, ranks)
        else:
            collect(out, ranks=ranks, mode="transpose")
        return
    if (os.getenv("HOST_KIND") != "github-hosted" or os.getenv("GITHUB_ACTIONS") != "true"
            or os.getenv("GITHUB_REPOSITORY") != "FelipeR1212/BESLE_v2.0"):
        raise RuntimeError("Run this test only on disposable GitHub-hosted runners")
    app = Path(os.environ["ProgramFiles"]) / "BESLE/2.1.1"
    setup = Path("package/BESLE-2.1.1-Windows-x64-Setup.exe").resolve()
    if app.exists() or digest(setup) != SETUP:
        raise ValueError("Wrong installer or host")
    subprocess.run([setup, "/VERYSILENT", "/SUPPRESSMSGBOXES", "/NORESTART"], check=True, timeout=240)
    if (digest(app / "BESLE.exe") != ENGINE or digest(app / "run-besle.ps1") != LAUNCHER
            or BUILD not in (app / "VERSION").read_text()):
        raise ValueError("Unexpected build")
    host = inventory(app / "BESLE.exe", True)
    host["test_revision"] = host["commit"]
    host["commit"] = BUILD
    host["installer_sha256"] = digest(setup)
    write(out / "host.json", host)
    system = Path(os.environ["SystemRoot"]) / "System32"
    env = ENV.copy()
    env["PATH"] = os.pathsep.join(map(str, [system, system.parent, system / "Wbem",
                                           system / "WindowsPowerShell/v1.0"]))
    for key in ("OPENBLAS_VERBOSE", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                "GOTO_NUM_THREADS", "GFORTRAN_UNBUFFERED_ALL", "MSMPI_PROGRESS_SPIN_LIMIT"):
        env.pop(key, None)
    if sweep:
        sweep_host(out, ranks, app, env)
    else:
        collect(out, app, env, ranks, mode="transpose")
    unavailable_scratch(app, ranks, out / "error-path", env)


if __name__ == "__main__":
    main(int(sys.argv[1]), "--sweep" in sys.argv[2:])
