"""Run the nine published Linux tests, P1/P2 and a large transient case."""
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
from statistics import fmean
import subprocess
import sys
from tempfile import TemporaryDirectory

from check_cases import measure
from p2_face import area_check
from check_static import field
from group_cases import build, cube
from runtime_inventory import case_record, inventory

HERE = Path(__file__).resolve().parent
REF = HERE / "reference"
CASES = ("static_tension", "static_tension_disp", "static_shear", "cavity_tension",
         "static_noflags", "static_qs_nosteps", "multireg_tension", "inverted", "transient3",
         "static_shear_supported")
FACES = ("P1A", "P1B", "P2A", "P2B")
BIG = "transient_17280"
RAMP = "groups_50"


def bar(path):
    # Ten matching, alternating reflections of the 192-triangle fixture.
    points, cells, normals = cube(HERE / "config/Model.dat")
    width = max(x for x, _, _ in points)
    with path.open("w") as f:
        print(10, file=f)
        print(10 * len(points), 3, file=f)
        for j in range(10):
            for x, y, z in points:
                print(j*width + (width-x if j % 2 else x), y, z, file=f)
        print(10 * len(cells), 3, file=f)
        for j in range(10):
            for tri in cells:
                print(*(v+j*len(points) for v in tri), file=f)
        print(10 * len(normals), 3, file=f)
        for j in range(10):
            for x, y, z in normals:
                print(-x if j % 2 else x, y, z, file=f)
        print(10, 1, file=f)
        for _ in range(10):
            print(len(cells), file=f)
        print("end", file=f)


def inputs(folder, case, ranks):
    mesh = folder / "Mesh/Tests"
    mesh.mkdir(exist_ok=True)
    material = folder / "Material/Data/Isotropic"
    if case == RAMP:
        # This is an independent two-region regression with the General
        # load history. It is deliberately distinct from the 57-region P3.
        tiny = folder.parent / "ramp_source"
        build(tiny, 2)
        for n in (1, 2):
            f = tiny / f"Groups/BCs_{n}.dat"
            header = f.read_text().splitlines()[:-2]
            with f.open("w") as dst:
                print(*header, sep="\n", file=dst)
                for i in range(1, 51):
                    a = 0 if n == 1 else 100.0*(i/50.0)
                    print(f"{a:27.15f}{0:27.15f}{a:27.15f}", file=dst)
        shutil.copytree(tiny, folder, dirs_exist_ok=True)
        config = (folder / "BESLE.nml").read_text().replace(
            "static_steps = 2", f"mpi_processes = {ranks}\n    static_steps = 50")
    elif case in FACES:
        (folder / "Mesh/Custom").mkdir(exist_ok=True)
        shutil.copyfile(HERE / "config/Model.dat", folder / "Mesh/Custom/Model.dat")
        shutil.copyfile(HERE / "config/Iso_nu03.dat", material / "Iso_nu03.dat")
        config = (HERE / f"config/{case}.nml").read_text()
    elif case == BIG:
        bar(folder / "Mesh/Box/Bar.dat")
        config = (REF / "transient3.nml").read_text().replace("'Transient'", "'Bar'").replace(
            "time_steps = 3", "time_steps = 1")
    else:
        config = (REF / f"{case}.nml").read_text()
        if case not in ("transient3", "multireg_tension"):
            name = re.search(r"mesh_file = '(\w+)'", config)[1] + ".dat"
            shutil.copyfile((HERE if name == "cube.dat" else REF) / name, mesh / name)
    config = re.sub(r"mpi_processes = \d+", f"mpi_processes = {ranks}", config)
    (folder / "BESLE.nml").write_text(config)


def metrics(case, folder, ranks, installed):
    log = (folder / "BESLE.log").read_text(encoding="utf-16" if installed else "utf-8", errors="replace")
    record = (folder / "Results/run_parameters.txt").read_text()
    files = sorted((folder / "Results").glob("*.vtk"),
                   key=lambda p: int(p.stem.partition("_")[2] or 0))
    count = 3 if case == "transient3" else 50 if case == RAMP else 1
    if (f"Active MPI processes: {ranks}" not in record or "TOTAL PROCESSING TIME" not in log or
            len(files) != count or "Message truncated" in log or "MUMPS ERROR" in log or
            [int(i) for i in re.findall(r"STEP :\s*(\d+)", log)] != list(range(1, count+1))):
        raise ValueError("Incorrect rank count, steps or solver status")
    if installed and (folder / "BESLE.nml").read_bytes() != (folder / "BESLE-used.nml").read_bytes():
        raise ValueError("Wrong configuration archived")
    out = dict(steps=count, ranks=ranks, displacement_l2_m=[])
    for f in files:
        tokens = f.read_text().split()
        pts = field(tokens, "POINTS", 3)
        u = field(tokens, "Disp", 3)
        s = field(tokens, "Sigma_ij", 6)
        e = field(tokens, "Epsilon_ij", 6)
        if not len(u) == len(s) == len(e) == len(pts) == len(field(tokens, "sigma_VM", 1)):
            raise ValueError("Mismatched field sizes")
        norm = math.sqrt(math.fsum(v*v for row in u for v in row))
        if not 0 < norm < math.inf:
            raise ValueError("Zero or nonfinite displacement")
        out["displacement_l2_m"].append(norm)
    if case == RAMP:
        if log.count("Reuse static LU factors") != 49 or log.count("Initialize an instance") != 1:
            raise ValueError("Wrong factorization count in 50-step regression")
        out["linearity_error"] = max(abs(v*50/norm/i-1) for i,v in enumerate(out["displacement_l2_m"], 1))
        if out["linearity_error"] > 1e-8:
            raise ValueError("Unexpected displacement history in linear ramp")
    x = [tuple(a-b for a, b in zip(p, d)) for p, d in zip(pts, u)]
    out["sigma11_MPa"] = fmean(row[0] for row in s)
    out["DOF"] = 3 * len(u)
    out["warnings"] = log.count("WARNING: the volume")
    if case in FACES:
        out.update(measure(files[0], p2=case.startswith("P2")))
        if case.startswith("P2"):
            fixed = [d for p, d in zip(x, u) if abs(p[0]) < 1e-10]
            if len(fixed) != 144 or any(any(d) for d in fixed):
                raise ValueError("Lost a fixed sample")
            out["fixed_samples"] = len(fixed)
            out["area_reference"] = area_check(out["initial_face"])
            out["guide_mean_pass"] = abs(out["ux"]/4.926e-6 - 1) <= 0.005
            if case == "P2B" and "NOTE: Transient=0 and Quasi_static=0" not in log:
                raise ValueError("Missing static fallback note")
        else:
            plane = case == "P1B"
            target = [4.55e-6, -1.95e-6, 0, 100, 0, 30] if plane else [5e-6, -1.5e-6, -1.5e-6, 100, 0, 0]
            for k, v in zip(("ux", "uy", "uz", "s11", "s22", "s33", "s23", "s13", "s12"), target+[0]*3):
                limit = 0.02 * (abs(v) if v else target[0] if k.startswith("u") else 100.)
                if abs(out[k] - v) > limit:
                    raise ValueError(f"P1 mismatch in {k}")
    elif case in ("static_tension", "static_tension_disp", "static_noflags", "static_qs_nosteps"):
        out["loaded_ux_m"] = fmean(d[0] for p, d in zip(x, u) if abs(p[0]-1) < 1e-6)
        if abs(out["loaded_ux_m"] * 2100 - 1) >= 0.01 or abs(out["sigma11_MPa"]-100) >= 1:
            raise ValueError("Uniaxial solution outside 1%")
        if case == "static_noflags" and "NOTE: Transient=0 and Quasi_static=0" not in log:
            raise ValueError("Missing static fallback note")
        if case in ("static_noflags", "static_qs_nosteps") and "NOTE: Static_steps < 1" not in log:
            raise ValueError("Missing default increment note")
    elif case.startswith("static_shear"):
        out["sigma12_MPa"] = fmean(row[5] for row in s)
        out["epsilon12"] = fmean(row[5] for row in e)
        out["mean_uz_m"] = fmean(row[2] for row in u)
        if abs(out["mean_uz_m"]) > 1e-5:
            if case == "static_shear_supported":
                raise ValueError("Spurious out-of-plane displacement with Z support")
            print("::warning::Original shear data leave vertical translation unconstrained. "
                  "Only the shear components are assessed for this data set.")
        if abs(out["sigma12_MPa"] / (210./2.6) - 1) >= 0.01 or abs(out["epsilon12"]*2000-1) >= 0.01:
            raise ValueError("Shear stress or strain outside 1%")
    elif case == "cavity_tension":
        nodes = [k for k,p in enumerate(x) if abs(math.dist(p, (0.5,)*3)-0.1) < 0.002]
        eq = [k for k in nodes if abs(x[k][0]-0.5)/math.dist(x[k], (0.5,)*3) < 0.25]
        out.update(cavity_samples=len(nodes), cavity_mean_m=fmean(math.hypot(*u[k]) for k in nodes),
                   kt=max(s[k][0] for k in eq)/100, face_MPa=fmean(r[0] for p,r in zip(x,s) if abs(p[0]-1)<1e-6))
        if len(nodes) != 960 or out["cavity_mean_m"] <= 0 or round(out["kt"], 2) != 1.82 or abs(out["face_MPa"]-100) >= 1:
            raise ValueError("Spherical cavity differs from coarse-mesh reference")
    elif case == "multireg_tension":
        if out["warnings"] or abs(out["sigma11_MPa"]-100) >= 1:
            raise ValueError("Three-region orientation or tension mismatch")
    elif case == "inverted":
        if out["warnings"] != 1 or "-1.0000E+00" not in log:
            raise ValueError("Missing inverted mesh warning")
    elif case == BIG:
        if not re.search(r"Size: N =\s*17280\b", log) or out["DOF"] != 17280:
            raise ValueError("Large transient system was not solved")
    return out


def verify_datum(log, result, expected):
    """Validate new runs separately from read-only audits of older binaries."""
    marker = "mean-Z datum set before recovery"
    if not expected:
        if marker in log or "Mean-Z " in log or "Static datum: mean-z" in log:
            raise ValueError("Unexpected Z reference")
        return
    if log.count(marker) != 1 or log.count(f"Static datum: mean-z ({expected})") != 1:
        raise ValueError("Incorrect or missing Z reference")
    if not abs(result["mean_uz_m"]) <= 1e-5:
        raise ValueError("Unresolved out-of-plane translation")
    values = []
    for key in ("relative RHS projection", "residual against original RHS", "residual against projected RHS"):
        value, = re.findall(r"Mean-Z "+key+r":\s+(\S+)", log)
        values.append(float(value))
    projection, original, projected = values
    if not (0 <= projection <= 1e-5 and 0 <= original and abs(projection-original) <= 1e-12
            and 0 <= projected <= 1e-10):
        raise ValueError("Inconsistent Z reference diagnostics")
    result["mean_z"] = dict(selection=expected, projection=projection, original=original, projected=projected)


def run(installed, temp):
    output = Path("packaging-tests/reference" if installed else "validation/solver/reference")
    output.mkdir(parents=True)
    env = os.environ.copy()
    for key in ("BESLE_CONFIG_FILE", "BESLE_MAX_STEPS", "BESLE_STATIC_DATUM"):
        env.pop(key, None)
    env.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
               OMPI_MCA_rmaps_base_oversubscribe="1")
    root = temp / "template"
    if installed:
        app = Path(os.environ["BESLE_TEST_INSTALL_DIR"])
        exe = app / "BESLE.exe"
        system = Path(env["SYSTEMROOT"]) / "System32"
        ps = system / "WindowsPowerShell/v1.0"
        env["PATH"] = os.pathsep.join(map(str, (system, system.parent, system / "Wbem", ps)))
        env.pop("OPENBLAS_CORETYPE", None)
        subprocess.run([ps / "powershell.exe", "-NoProfile", "-ExecutionPolicy", "Bypass",
                        "-File", app / "run-besle.ps1", "-Mode", "Create", "-OutputRoot", root, "-NoPause"],
                       env=env, check=True, timeout=60)
        root, = root.iterdir()
    else:
        exe = Path("build/bin/BESLE").resolve()
        for name in ("Mesh/Box/Input_data.dat", "Mesh/Box/Transient.dat",
                     "Material/Data/Isotropic/Material_7.dat", "Material/Data/Isotropic/Material_9.dat"):
            (root / name).parent.mkdir(exist_ok=True, parents=True)
            shutil.copyfile(Path("BESLE_ROOT") / name, root / name)
    report = {"binary_sha256": hashlib.sha256(exe.read_bytes()).hexdigest(), "cases": {}, "errors": {}}
    env["OPENBLAS_VERBOSE"] = "2"
    runtime = {"host": inventory(exe, installed), "cases": {}}
    (output / "runtime.json").write_text(json.dumps(runtime, indent=2)+"\n")
    for ranks in ((2, 4, 8) if installed else (4, 8)):
        cases = CASES + FACES if installed or ranks == 4 else ()
        if ranks == 8:
            cases += (RAMP, BIG)
        for case in cases:
            key = f"n{ranks}/{case}"
            print("Testing", key, flush=True)
            folder, dest = temp / key, output / key
            dest.mkdir(parents=True)
            shutil.copytree(root, folder)
            for name in ("Results", "OOC"):
                (folder / name).mkdir(exist_ok=True)
            inputs(folder, case, ranks)
            command = ([system / "cmd.exe", "/d", "/c", "run-this-simulation.cmd"] if installed
                       else ["mpiexec", "-n", str(ranks), exe])
            try:
                with (folder / ("console.log" if installed else "BESLE.log")).open("wb") as log:
                    subprocess.run(command, cwd=folder, env=env, stdin=subprocess.DEVNULL,
                                   stdout=log, stderr=subprocess.STDOUT, check=True, timeout=540)
                result = metrics(case, folder, ranks, installed)
                log = (folder/"BESLE.log").read_text(encoding="utf-16" if installed else "utf-8", errors="replace")
                verify_datum(log, result, "auto" if case == "static_shear" else None)
                if result.get("guide_mean_pass") is False:
                    print(f"::warning::{key} ran, but its sample mean failed the historical 0.5% P2 guide criterion.")
                print("EXECUTED", key, result, flush=True)
                report["cases"][key] = result
            except (ValueError, OSError, subprocess.SubprocessError) as error:
                print("FAIL", key, str(error), flush=True)
                report["errors"][key] = str(error)
            finally:
                runtime["cases"][key] = case_record(folder, ranks, installed, env)
                if not runtime["cases"][key]["observed_kernels"]:
                    print(f"::warning::No observed OpenBLAS kernel for {key}.")
                (output / "runtime.json").write_text(json.dumps(runtime, indent=2)+"\n")
                for name in ("BESLE.nml", "BESLE-used.nml", "BESLE.log", "console.log"):
                    if (folder / name).exists():
                        shutil.copyfile(folder / name, dest / name)
                shutil.copytree(folder / "Results", dest / "Results")
                if case == RAMP:
                    shutil.copytree(folder / "Groups", dest / "Groups")
                (output / "summary.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    p2 = {key: row["guide_mean_pass"] for key, row in report["cases"].items()
          if "guide_mean_pass" in row}
    expected = 6 if installed else 2
    p2_status = "missing" if len(p2) != expected else "passed" if all(p2.values()) else "failed"
    area = [row["area_reference"]["status"] for row in report["cases"].values()
            if "area_reference" in row]
    area_status = ("missing" if len(area)!=expected or "missing" in area else
                   "passed" if all(s=="passed" for s in area) else "failed")
    lines = ["### BESLE regression coverage", "",
             f"- Execution checks passed for {len(report['cases'])} cases. Failures: {len(report['errors'])}.",
             f"- Internal P2 area means ({expected} expected): **{area_status}**. Passed: {area.count('passed')}.",
             f"- Historical P2 sample means ({expected} expected): **{p2_status}**. Passed: {sum(p2.values())}.",
             "- P3 full solve and cross-platform equivalence are separate checks.",
             "- This job alone cannot approve a release. See tests/solver/acceptance.py.", ""]
    print("\n".join(lines))
    report["scope"] = {"P2_mean": p2_status, "P2_area": area_status, "P3": "not assessed", "equivalence": "not assessed"}
    (output / "summary.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    if os.environ.get("GITHUB_STEP_SUMMARY"):
        with open(os.environ["GITHUB_STEP_SUMMARY"],"a",encoding="utf-8") as f:
            print("\n".join(lines),file=f)
    if report["errors"]:
        raise ValueError(report["errors"])
    if area_status != "passed":
        raise ValueError("Incomplete or failed P2 area test")


if __name__ == "__main__":
    with TemporaryDirectory(prefix="besle-cases-") as tmp:
        run("--installed" in sys.argv, Path(tmp))
