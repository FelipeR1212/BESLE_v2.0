"""Exercise the native MPI binary with bad inputs and check saved provenance."""
import json
import os
from pathlib import Path
import re
from shutil import copytree, ignore_patterns, rmtree
import subprocess
import sys


def settings(text):
    body = text.upper().split("&BESLE_CONFIG", 1)[1]
    return set(re.findall(r"\b([A-Z][A-Z_0-9]*)\s*=", body))


def native_path(path):
    # MSYS2 Python uses /d/... whereas MS-MPI and MinGW use D:/...
    if sys.platform.startswith(("cygwin", "msys")):
        return subprocess.check_output(["cygpath", "-am", str(path)], text=True).strip()
    return str(path)


def check_records(root):
    keys = settings(Path("BESLE_ROOT/BESLE.nml").read_text())
    if len(keys) != 29:
        raise ValueError("Expected 29 template keys")
    cases = ["static", "transient", "legacy", "half", "P1A", "P1B", "P2A", "P2B",
             "groups1", "groups2", "shear", "P3"]
    if (root / "auto-blas").exists():
        cases.append("auto-blas")
    for name in cases:
        directory = root / name
        data = (directory / "Results/run_parameters.txt").read_text()
        log = (directory / ("inputs.log" if name == "P3" else "BESLE.log")).read_text()
        transient = name in {"transient", "legacy", "half", "auto-blas"}
        steps = 50 if name == "P3" else 2 if name.startswith("groups") else 1
        ranks = 8 if name == "P3" else 2
        for text in (data, log):
            if not keys.issubset(settings(text)) or f"Active MPI processes: {ranks}" not in text:
                raise ValueError(f"{name}: missing effective parameters")
            if f"Steps scheduled: {steps}" not in text:
                raise ValueError(f"{name}: incorrect effective step limit")
        for k, v in {"TRANSIENT": int(transient), "QUASI_STATIC": int(not transient),
                     "TIME_STEPS": 200 if transient else 0,
                     "STATIC_STEPS": 0 if transient else steps}.items():
            if not re.search(rf"\b{k}\s*=\s*{v}\b", data.upper()):
                raise ValueError(f"{name}: effective {k} differs from {v}")
        kernel = "automatic" if name == "auto-blas" else os.getenv("OPENBLAS_CORETYPE", "automatic")
        if f"OPENBLAS_CORETYPE: {kernel}" not in data:
            raise ValueError(f"{name}: wrong OpenBLAS setting")
    print(f"PASS: 29 effective settings in {len(cases)} records and logs, including P3 input setup")


def test(root, mpi, solver):
    check_records(root)
    failures = {}
    ignored = ignore_patterns("Results", "OOC", "*.log", "*.cmd", "history")

    def reject(name, expected, setting="", *, fixture=None, remove=None, modify=None,
               ranks=2, env=None, path=None, no_config=False):
        directory = root / "invalid" / name
        if fixture:
            copytree(root / fixture, directory, ignore=ignored)
        else:
            directory.mkdir(parents=True)
        (directory / "Results").mkdir()
        (directory / "OOC").mkdir()
        if not no_config and not fixture:
            (directory / "BESLE.nml").write_text(f"&BESLE_CONFIG\n {setting}\n/\n")
        if remove:
            (directory / remove).unlink()
        if modify:
            file, transform = modify
            file = directory / file
            file.write_text(transform(file.read_text()))
        code, log = run(directory, ranks, env)
        if not code or "BESLE CONFIGURATION ERROR:" not in log or expected not in log:
            raise ValueError(f"{name}: expected rejection containing {expected!r}, got {code}\n{log[-1500:]}")
        if "COMPLETED!" in log or "STEP :" in log or any((directory / "Results").iterdir()):
            raise ValueError(f"{name}: work started after input failure")
        if path:
            full = native_path(directory / path).replace(chr(92), "/")
            if full.lower() not in log.replace(chr(92), "/").lower():
                raise ValueError(f"{name}: expected absolute path {full}\n{log[-1500:]}")
        failures[name] = {"exit": code, "expected": expected, "path": path}
        # Keep the failing input, diagnostic and recipe. Avoid duplicating a full
        # coefficient database per test in the uploaded artifact.
        for subdir in ("Material", "Mesh", "Groups"):
            if (directory / subdir).exists():
                rmtree(directory / subdir)

    def run(directory, ranks, env):
        result = subprocess.run([mpi, "-n", str(ranks), solver], cwd=directory,
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                env={**os.environ, **(env or {})}, timeout=120)
        log = result.stdout.decode(errors="replace")
        (directory / "BESLE.log").write_text(log, encoding="utf-8")
        return result.returncode, log

    reject("modes", "transient and quasi_static cannot both be 1", "transient=1, quasi_static=1")
    reject("face", "box_face_3 needs", "box_face_3=0,1,0,2,0,0")
    reject("groups", "fileplace_BCs is required", "bc_groups=2")
    reject("materials", "material_coefficients_database is required", "n_materials=2")
    reject("integration", "int_type must be", "int_type=3")
    reject("missing", "Cannot open BESLE.nml", no_config=True, path="BESLE.nml")
    reject("explicit", "Cannot open BESLE_CONFIG_FILE",
           env={"BESLE_CONFIG_FILE": "missing file.nml"}, path="missing file.nml")
    reject("unknown", 'Unknown BESLE_CONFIG parameter "box_faec_3"', "box_faec_3=1")
    reject("wrong-type", "Invalid BESLE_CONFIG", "static_steps='oops'")
    reject("one-rank", "At least 2 active MPI processes", ranks=1)
    reject("requested-ranks", "mpi_processes must be", "mpi_processes=1")
    reject("bad-limit", "BESLE_MAX_STEPS must be", env={"BESLE_MAX_STEPS": "0"})
    reject("time", "time_steps must be positive", "time_steps=0")
    reject("interval", "dt must be positive", "dt=0")
    reject("density", "density must be greater", "density=-1")
    reject("nan", "dt and density must be finite", "dt=NaN")
    reject("inf", "box_face_2 needs finite values", "box_face_2=Infinity,1,0,1,0,1")
    reject("single-name", "material_coefficients_file must not be empty", "material_coefficients_file=''")
    for name, fixture, file in [("mesh", "static", "Mesh/cube.dat"),
                                ("single", "static", "Material/Material_9.dat"),
                                ("list", "groups2", "Material/Test/List_Mat.dat"),
                                ("coefficient", "groups2", "Material/Test/Mat_1.dat"),
                                ("second-group", "groups1", "Groups/BCs_2.dat")]:
        reject(name, "Cannot open input file", fixture=fixture, remove=file, path=file)

    def line(text, n, new):
        lines = text.splitlines()
        lines[n] = new
        return "\n".join(lines) + "\n"

    for name, fixture, file, message, transform in [
            ("point", "static", "Mesh/cube.dat", "Invalid point coordinates", lambda t: line(t, 2, "0 NaN 1")),
            ("index", "static", "Mesh/cube.dat", "Invalid triangle connectivity",
             lambda t: line(t, int(t.splitlines()[1].split()[0]) + 3, "1 2 999999")),
            ("region", "static", "Mesh/cube.dat", "Invalid number of elements per region",
             lambda t: line(t, -2, "1")),
            ("fourier", "static", "Material/Material_9.dat", "Invalid Fourier coefficients",
             lambda t: t.rstrip().rsplit("\n", 1)[0]),
            ("short-map", "groups2", "Material/Test/List_Mat.dat", "Missing or invalid material ID", lambda t: "0\n"),
            ("bad-id", "groups1", "Groups/BCs_2.dat", "Invalid or repeated group element",
             lambda t: line(t, 1, "999999")),
            ("repeat-id", "groups2", "Groups/BCs_1.dat", "Invalid or repeated group element",
             lambda t: line(t, 1, t.splitlines()[2])),
            ("type", "groups2", "Groups/BCs_1.dat", "Invalid group boundary type",
             lambda t: line(t, -3, "0 1 9")),
            ("truncated", "groups2", "Groups/BCs_2.dat", "Missing or invalid group load row",
             lambda t: t.rstrip().rsplit("\n", 1)[0]),
            ("nan-load", "groups1", "Groups/BCs_2.dat", "Missing or invalid group load row",
             lambda t: line(t, -1, "0 NaN 0"))]:
        reject(name, message, fixture=fixture, modify=(file, transform), path=file)
    reject("output", "Cannot save effective parameters", fixture="static",
           modify=("BESLE.nml", lambda t: t.replace("'Results/'", "'missing/'")),
           path="missing/run_parameters.txt")
    (root / "invalid/status.json").write_text(json.dumps(failures, indent=2) + "\n")
    print(f"PASS: {len(failures)} native MPI input rejections with nonzero status and no output")

    # Reuse the actual serialized settings with a custom path, without an
    # implicit BESLE.nml. A mismatch between requested and active MPI counts
    # must be visible, and must leave the numerical result unchanged.
    directory = root / "replay with spaces"
    copytree(root / "static", directory, ignore=ignored)
    (directory / "BESLE.nml").unlink()
    (directory / "Results").mkdir()
    (directory / "OOC").mkdir()
    record = (root / "static/Results/run_parameters.txt").read_text()
    record = re.sub(r"(?i)MPI_PROCESSES\s*=\s*2", "MPI_PROCESSES=4", record)
    cfg = directory / "saved settings.nml"
    cfg.write_text(record)
    code, log = run(directory, 2, {"BESLE_CONFIG_FILE": native_path(cfg)})
    if code or "Warning: BESLE.nml requests 4" not in log:
        raise ValueError(f"Failed to replay saved namelist\n{log[-1500:]}")
    if (directory / "Results/Results.vtk").read_bytes() != (root / "static/Results/Results.vtk").read_bytes():
        raise ValueError("Replaying the recorded case changed the VTK")
    print("PASS: saved static settings reproduce the VTK byte for byte with two active ranks")


if __name__ == "__main__":
    test(Path(sys.argv[1]), sys.argv[2], sys.argv[3])
