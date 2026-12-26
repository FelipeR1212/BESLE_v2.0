"""Use only inside the isolated installer coexistence test, with both versions installed.

Repeat the near-zero density control from run-config.sh using the actual
published 2.1.0-rc1 package. This does not identify the author's installation,
density, time step or exact post-processing method.
"""
import json
import os
from pathlib import Path
import re
import shutil
import subprocess

from p2_face import area_check, inspect
from regression import inputs
from runtime_inventory import inventory, identity

TRIAL = "transient = 1, time_steps = 1, dt = 1.d-6, density = 1.d-12"


def edition(text):
    if text.count("transient = 0") != 1 or "quasi_static" in text or "density" in text:
        raise ValueError("Expected P2B")
    return text.replace("transient = 0", TRIAL)


def trace_control(home, target, env, n):
    # The old PowerShell launcher treats diagnostic stderr as an exception.
    # Run a separate copy of the same case directly. Do not change that launcher
    # or attribute the observed kernel to a run that did not log it.
    mpi = Path(os.environ["ProgramFiles"]) / "Microsoft MPI/Bin/mpiexec.exe"
    dest = target/"direct"
    for sub in ("Mesh/Custom", "Material/Data/Isotropic", "Results", "OOC"):
        (dest/sub).mkdir(parents=True, exist_ok=True)
    for file in ("BESLE.nml","Mesh/Custom/Model.dat","Material/Data/Isotropic/Iso_nu03.dat"):
        shutil.copyfile(target/Path(file).name, dest/file)
    child = dict(env, OPENBLAS_VERBOSE="2", BESLE_CONFIG_FILE=str(dest/"BESLE.nml"))
    with (dest/"BESLE.log").open("wb") as log:
        subprocess.run([mpi, "-n", str(n), home/"BESLE.exe"], cwd=dest, env=child,
                       stdout=log, stderr=subprocess.STDOUT, timeout=240, check=True)
    result, = (dest/"Results").glob("*.vtk")
    return identity(result)


def collect(app, create, output):
    if (os.name != "nt" or os.getenv("GITHUB_ACTIONS") != "true" or
            os.getenv("HOST_KIND") != "github-hosted" or
            os.getenv("GITHUB_REPOSITORY") != "FelipeR1212/BESLE_v2.0"):
        raise ValueError("Requires the disposable coexistence job")
    system = Path(os.environ["SystemRoot"]) / "System32"
    env = os.environ.copy()
    env["PATH"] = os.pathsep.join(map(str, [system, system.parent, system/"Wbem",
                                         system/"WindowsPowerShell/v1.0"]))
    for key in ("OPENBLAS_CORETYPE", "BESLE_MAX_STEPS", "BESLE_DRM_MASS", "BESLE_CONFIG_FILE",
                "BESLE_LOCAL_SHARED_CPU", "BESLE_STRESS_RECOVERY"):
        env.pop(key, None)
    env.pop("OPENBLAS_VERBOSE", None)
    env.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               MKL_NUM_THREADS="1", GOTO_NUM_THREADS="1", MSMPI_PROGRESS_SPIN_LIMIT="16")
    report = {}
    for version, home in app.items():
        record = inventory(home/"BESLE.exe", True)
        record.update(launcher=identity(home/"run-besle.ps1"))
        (output / (version+"-host.json")).write_text(json.dumps(record, indent=2), encoding="utf8")
    failed = []
    for n in (8, 2, 4):
        for version, case in (("new","control"), ("new","P2A"), ("new","P2B"), ("old","control")):
            label = f"p2-{version}-{case}-{n}"
            target = output / label
            target.mkdir()
            folder = create(version, label)
            inputs(folder, "P2B" if case == "control" else case, n)
            nml = folder / "BESLE.nml"
            if case == "control":
                nml.write_text(edition(nml.read_text()), encoding="ascii")
            for rel in ("Mesh/Custom/Model.dat", "Material/Data/Isotropic/Iso_nu03.dat", "BESLE.nml",
                        "run-this-simulation.cmd"):
                shutil.copyfile(folder/rel, target/(Path(rel).name + (".txt" if rel.endswith(".cmd") else "")))
            try:
                with (target/"console.log").open("wb") as f:
                    p = subprocess.run([system/"cmd.exe", "/d", "/c", "run-this-simulation.cmd"],
                                       cwd=folder, env=env, input=b"\r\n", timeout=240,
                                       stdout=f, stderr=subprocess.STDOUT)
            finally:
                for name in ("BESLE.log", "BESLE-used.nml"):
                    if (folder/name).is_file():
                        shutil.copyfile(folder/name, target/name)
                if (folder/"Results").is_dir():
                    shutil.copytree(folder/"Results", target/"Results")
            raw = (target/"BESLE.log").read_bytes()
            log = raw.decode("utf-16" if raw.startswith(b"\xff\xfe") else "utf-8", errors="replace")
            problems = re.findall(r"INFOG\(1\)\s*=\s*(-\d+)", log)
            if p.returncode or problems or "Run completed successfully." not in (target/"console.log").read_text(errors="replace"):
                failed.append(label)
                report[label] = dict(exit=p.returncode, nml=identity(nml), status="failed",
                                     infog1=sorted(set(problems)), executable=identity(app[version]/"BESLE.exe"),
                                     vtk=[identity(f) for f in (target/"Results").glob("*.vtk")])
                print("::error::", label, report[label], flush=True)
                (output/"faces.json").write_text(json.dumps(report, indent=2, allow_nan=False), encoding="utf8")
                continue
            if (nml.read_bytes() != (target/"BESLE-used.nml").read_bytes()
                or re.findall(r"Active MPI processes:\s*(\d+)", log) != [str(n)]
                or re.findall(r"STEP :\s*(\d+)", log) != ["1"] or "TOTAL PROCESSING TIME" not in log
                or "MUMPS ERROR" in log or "BESLE ABORTED" in log):
                raise ValueError(f"{label}: incomplete or inconsistent solve")
            result, = (target/"Results").glob("*.vtk")
            face = inspect(result)
            report[label] = dict(exit=p.returncode, nml=identity(nml), result=identity(result),
                                 cores=re.findall(r"\bCore:\s*([\w-]+)",log), face=face,
                                 area=area_check(face), executable=identity(app[version]/"BESLE.exe"))
            if version == "old":
                report[label]["direct"] = trace_control(app[version], target, env, n)
            print(label, "samples", face["samples"], "mean", face["sampled_mean_m"],
                  "maximum", face["max_m"], "area", face["area_mean_m"], flush=True)
            (output/"faces.json").write_text(json.dumps(report, indent=2, allow_nan=False), encoding="utf8")
    return failed
