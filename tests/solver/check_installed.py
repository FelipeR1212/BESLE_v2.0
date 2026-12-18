"""Validate a clean Windows installation using the project's own CMD helpers."""
from hashlib import sha256
import json
import os
from pathlib import Path
from shutil import copyfile, copytree
import struct
import subprocess
from tempfile import TemporaryDirectory

from check_cases import check_configured
from check_constraints import check as check_constraints, fields
from check_inputs import settings
from group_cases import build
from installed_profile import verify as verify_profile
from installed_dispatch import check as check_dispatch


def checksum_entry(row):
    # GNU sha256sum uses a space for text and an asterisk for binary (MSYS2).
    if row[64:66] not in ("  ", " *") or not row[66:] or len(bytes.fromhex(row[:64])) != 32:
        raise ValueError(f"Malformed checksum: {row}")
    return row[:64], Path(row[66:])


def verify_package(app, evidence):
    manifest = "BUNDLED-FILES.sha256"
    staged = Path("packaging/windows/stage") / manifest
    if staged.read_bytes() != (app / manifest).read_bytes():
        raise ValueError("The installed manifest differs from the build manifest")
    files = {}
    for row in staged.read_text(encoding="utf-8").splitlines():
        digest, rel = checksum_entry(row)
        if rel.is_absolute() or ".." in rel.parts or rel in files:
            raise ValueError(f"Invalid manifest path {rel}")
        data = (app / rel).read_bytes()
        if sha256(data).hexdigest() != digest:
            raise ValueError(f"Installed file differs: {rel}")
        files[rel] = digest
        if rel.suffix.lower() in (".exe", ".dll") and rel.parent == Path("."):
            offset, = struct.unpack_from("<I", data, 60)
            if data[:2] != b"MZ" or data[offset:offset+6] != b"PE\0\0\x64\x86":
                raise ValueError(f"Expected a native AMD64 binary: {rel}")
    expected = {p.relative_to(staged.parent) for p in staged.parent.rglob("*")
                if p.is_file() and p != staged}
    if set(files) != expected:
        raise ValueError("Incomplete or unexpected manifest entries")
    version = (app / "VERSION").read_text().splitlines()
    if version[0] != "BESLE for Windows 2.1.1 (test build)" or version[-1] != "Git commit " + os.environ["GITHUB_SHA"]:
        raise ValueError("Version or commit mismatch")
    if '$version = "2.1.1"' not in (app / "run-besle.ps1").read_text(encoding="utf-8"):
        raise ValueError("Launcher version mismatch")
    verify_profile(Path("build"), staged.parent, app, evidence, files[Path("BESLE.exe")])
    record = dict(version=version, verified_files=len(files), directory=str(app),
                  amd64=sorted(p.name for p in files if p.parent == Path(".") and
                               p.suffix.lower() in (".exe", ".dll")))
    (evidence / "package.json").write_text(json.dumps(record, indent=2) + "\n")
    print("PASS: installed payload", record, flush=True)


def run(cmd, cwd, env, dest, success=True):
    proc = subprocess.run(cmd, cwd=cwd, env=env, stdin=subprocess.DEVNULL,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=240)
    dest.write_bytes(proc.stdout)
    text = proc.stdout.decode(errors="replace")
    if (proc.returncode == 0) != success:
        raise ValueError(f"{dest}: unexpected exit {proc.returncode}\n{text[-1800:]}")
    return text, proc.returncode


def prepare(project, case, temp):
    fixtures = Path(__file__).parent / "config"
    config = project / "BESLE.nml"
    if case.startswith("groups"):
        fixture = temp / ("fixture-" + case)
        build(fixture, int(case[-1]))
        copytree(fixture, project, dirs_exist_ok=True)
    elif case == "shear":
        copyfile(fixtures / "shear.nml", config)
        copyfile(fixtures.parent / "cube.dat", project / "Mesh/cube.dat")
        copyfile(project / "Material/Data/Isotropic/Material_7.dat", project / "Material/Material_7.dat")
    else:
        (project / "Mesh/Custom").mkdir(exist_ok=True)
        copyfile(fixtures / "Model.dat", project / "Mesh/Custom/Model.dat")
        copyfile(fixtures / "Iso_nu03.dat", project / "Material/Data/Isotropic/Iso_nu03.dat")
        if case == "P2control":
            text = (fixtures / "P2B.nml").read_text()
            config.write_text(text.replace("transient = 0", "transient = 1, time_steps = 1, dt = 1.d-6, density = 1.d-12"))
        else:
            copyfile(fixtures / f"{case}.nml", config)


def validate(evidence):
    if (evidence / "P2A/Results/Results.vtk").read_bytes() != (evidence / "P2B/Results/Results.vtk").read_bytes():
        raise ValueError("Explicit and implicit static cases differ")
    x, u = fields((evidence / "P2A/Results/Results.vtk").read_text().split())
    clamp = [d for p, d in zip(x, u) if abs(p[0]) < 1e-10]
    if len(clamp) != 144 or any(any(d) for d in clamp):
        raise ValueError("Incorrect P2 clamp")
    check_configured(evidence, {"clamped_samples": len(clamp), "P2control_source": "installed executable"})
    check_constraints(evidence)


def check(app, temp):
    evidence = Path("packaging-tests/corrected")
    evidence.mkdir(parents=True)
    verify_package(app, evidence)
    keys = settings((app / "BESLE.nml").read_text())
    if len(keys) != 29:
        raise ValueError("Expected 29 installed settings")
    # Windows os.environ is case insensitive, but a plain dict copy is not.
    system = Path(os.environ["SYSTEMROOT"]) / "System32"
    env = os.environ.copy()
    powershell = system / "WindowsPowerShell/v1.0"
    env["PATH"] = os.pathsep.join(map(str, (system, system.parent, system / "Wbem", powershell)))
    env.pop("OPENBLAS_CORETYPE", None)
    helper = [system / "cmd.exe", "/d", "/c", "run-this-simulation.cmd"]
    status = {}
    for case in ("P1A", "P1B", "P2A", "P2B", "P2control", "shear", "groups1", "groups2"):
        print("Running installed", case, flush=True)
        output = temp / case
        dest = evidence / case
        dest.mkdir()
        run([powershell / "powershell.exe", "-NoProfile", "-ExecutionPolicy", "Bypass", "-File",
             app / "run-besle.ps1", "-Mode", "Create", "-OutputRoot", output, "-NoPause"],
            temp, env, dest / "create.log")
        project, = output.iterdir()
        prepare(project, case, temp)
        text, status[case] = run(helper, project, env, dest / "console.log")
        if "Run completed successfully." not in text:
            raise ValueError(f"{case}: missing launcher confirmation")
        for name in ("BESLE.log", "BESLE.nml", "BESLE-used.nml"):
            copyfile(project / name, dest / name)
        copytree(project / "Results", dest / "Results")
        if (dest / "BESLE.nml").read_bytes() != (dest / "BESLE-used.nml").read_bytes():
            raise ValueError(f"{case}: saved input differs")
        log = (dest / "BESLE.log").read_text(encoding="utf-16")
        record = (dest / "Results/run_parameters.txt").read_text()
        steps = 2 if case.startswith("groups") else 1
        if (settings(record) != keys or not keys.issubset(settings(log)) or
                "Active MPI processes: 2" not in record or "OPENBLAS_CORETYPE: automatic" not in record or
                f"Steps scheduled: {steps}" not in record or len(list((dest / "Results").glob("*.vtk"))) != steps):
            raise ValueError(f"{case}: incorrect run record or result count")
        if steps == 2 and "Element groups override" not in log:
            raise ValueError("Missing element-group message")
        if case == "P2B":
            if "NOTE: Transient=0 and Quasi_static=0" not in log:
                raise ValueError("Missing automatic static mode message")
            (project / "Mesh/Custom/Model.dat").unlink()
            text, status["missing_mesh"] = run(helper, project, env, dest / "missing-mesh.log", False)
            if ("Run failed." not in text or "Run completed successfully." in text or "Model.dat" not in text or
                    list((project / "Results").glob("*.vtk"))):
                raise ValueError("A failed simulation reported success or left results")
            archived, = (project / "history").iterdir()
            for file in ("Results/Results.vtk", "Results/run_parameters.txt", "BESLE-used.nml", "BESLE.log"):
                if (archived / file).read_bytes() != (dest / file).read_bytes():
                    raise ValueError(f"Archived file differs: {file}")
    (evidence / "exit-codes.json").write_text(json.dumps(status, indent=2) + "\n")
    validate(evidence)
    check_dispatch(app, temp, evidence, env, run)


if __name__ == "__main__":
    with TemporaryDirectory(prefix="BESLE installed ") as directory:
        check(Path(os.environ["BESLE_TEST_INSTALL_DIR"]), Path(directory))
