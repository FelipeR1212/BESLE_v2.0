"""Windows only. Run the configured PowerShell launcher against the real exe."""
import json
from pathlib import Path
from shutil import copyfile, copytree, ignore_patterns
import subprocess
import sys

from check_inputs import native_path


def check(root):
    launcher = Path("build/bin/run-besle.ps1").resolve()
    copyfile("build/packaging/run-besle.ps1", launcher)
    arguments = ["powershell.exe", "-NoLogo", "-NoProfile", "-ExecutionPolicy", "Bypass", "-File"]
    folder = root / "launcher"
    project = folder / "project with spaces"
    copytree(root / "static", project, ignore=ignore_patterns("OOC", "Results", "*.log"))
    for name in ("General", "Polycrystal"):
        (project / "Mesh" / name).mkdir()
    config = project / "BESLE.nml"
    original = config.read_text()
    status = {}

    def run(name, command, expected, ok):
        result = subprocess.run(arguments + command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                timeout=150)
        log = result.stdout.decode(errors="replace")
        (folder / f"{name}.log").write_text(log, encoding="utf-8")
        if (result.returncode == 0) != ok or expected not in log:
            raise ValueError(f"{name}: unexpected status {result.returncode}\n{log[-1800:]}")
        if not ok and ("Run failed." not in log or "Run completed successfully." in log):
            raise ValueError(f"{name}: incorrect launcher failure message")
        status[name] = result.returncode

    run("reader", ["tools/test_mpi_launcher.ps1", "-LauncherPath", native_path(launcher)],
        "MPI reader tests passed.", True)
    args = [native_path(launcher), "-ProjectPath", native_path(project), "-Mode", "Configured", "-NoPause"]
    run("valid", args, "Run completed successfully.", True)
    profile = json.loads((project / "Results/numerical-profile.json").read_text())
    if (profile["profile"] != "Standard" or profile["mpi_processes"] != 2 or
            profile["frontal_lu"] or not profile["executable_sha256"] or
            (launcher.parent / "libopenblas.dll").is_file() != bool(profile["openblas_sha256"])):
        raise ValueError("Incorrect developer build profile")
    vtk = project / "Results/Results.vtk"
    record = project / "Results/run_parameters.txt"
    emitted = {f: (project / f).read_bytes() for f in ("Results/run_parameters.txt", "BESLE.log",
                                                      "BESLE-used.nml", "Results/Results.vtk",
                                                      "Results/numerical-profile.json")}
    if not record.is_file() or vtk.read_bytes() != (root / "static/Results/Results.vtk").read_bytes():
        raise ValueError("Launcher and direct execution differ")

    config.write_text(original.replace("mpi_processes = 2", "mpi_processes = 1"))
    run("invalid-mpi", args, "mpi_processes must be", False)
    if (project / "history").exists() or not vtk.is_file():
        raise ValueError("Launcher moved valid results for an invalid MPI process count")
    config.write_text(original.replace("mesh_file = 'cube'", "mesh_file = 'wrong'"))
    run("invalid-mesh", args, "MPI exited with code", False)
    if "wrong.dat" not in (project / "BESLE.log").read_text(encoding="utf-16"):
        raise ValueError("Launcher did not keep MPI error details")
    if vtk.exists() or record.exists():
        raise ValueError("Failed run left output in the project")
    archived, = (project / "history").iterdir()
    if any((archived / f).read_bytes() != prior for f, prior in emitted.items()):
        raise ValueError("Saved input, log, record or VTK changed in history")
    config.unlink()
    run("missing-nml", args, "project does not contain BESLE.nml", False)
    config.write_text(original.replace("'Results/'", "'custom output/'"))
    (project / "custom output").mkdir()
    run("custom", args, "Run completed successfully.", True)
    if (project / "custom output/Results.vtk").read_bytes() != emitted["Results/Results.vtk"]:
        raise ValueError("Unexpected result under a custom output path")
    (folder / "status.json").write_text(json.dumps(status, indent=2) + "\n")
    print("PASS: Windows launcher, saved effective settings, errors, custom output and history")


if __name__ == "__main__":
    check(Path(sys.argv[1]))
