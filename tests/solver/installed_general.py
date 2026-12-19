"""Run the installed General generator and solver under the original P3 loads.

Use the opt-in frontal backend in an isolated child environment. Preserve
the default MUMPS checks and their failures separately. Run only on a clean
x64 test machine with enough temporary space for both scratch streams.
"""
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
from tempfile import TemporaryDirectory
import time

from audit_front import audit
from check_p3 import check as check_p3
from installed_profile import digest
from regression import inputs, metrics
from runtime_inventory import inventory, case_record


def execute(argv, folder, env, path, budget):
    with path.open("wb") as file:
        proc = subprocess.Popen(argv, cwd=folder, env=env, stdout=file,
                                stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL)
        try:
            proc.wait(timeout=budget)
        except subprocess.TimeoutExpired:
            # Stop only this test's shell and the child processes it launched.
            subprocess.run([Path(os.environ["SystemRoot"])/"System32/taskkill.exe",
                            "/PID", str(proc.pid), "/T", "/F"], check=False, timeout=30)
            proc.wait(timeout=30)
            raise
    if proc.returncode:
        raise ValueError(f"{path} returned {proc.returncode}: {path.read_text(errors='replace')[-1200:]}")


def normalized(path):
    return hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def general(project, dest, env, cmd):
    gen = Path("Mesh/General")
    nml = gen / "General.nml"
    expected = Path("BESLE_ROOT")/nml
    if normalized(project/nml) != normalized(expected):
        raise ValueError("The installed General defaults do not match the input file")
    execute(cmd + ["run-general.cmd"], project/gen, env, dest/"generate.log", 120)
    if normalized(project/gen/"General-used.nml") != normalized(expected):
        raise ValueError("The General generator did not archive the original configuration")
    files = [nml, gen/"Meshes/Obj/mesh.obj", gen/"Meshes/DAT/Input_data.dat",
             gen/"BCs/BCs_Obj/BCs_1.obj", gen/"BCs/BCs_Obj/BCs_2.obj",
             gen/"BCs/BCs_DAT/BCs_1.dat", gen/"BCs/BCs_DAT/BCs_2.dat"]
    files += [Path("Material/Data/Others/Composite") / name
              for name in ("Mat_0.dat","Mat_1.dat","List_Mat.dat")]
    shutil.copyfile(Path(__file__).parent/"config/P3.nml", project/"BESLE.nml")
    fingerprints = {}
    for name in files:
        (dest/name).parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(project/name, dest/name)
        fingerprints[name.as_posix()] = normalized(project/name)
    fingerprints["BESLE.nml"] = normalized(project/"BESLE.nml")
    return fingerprints


def run(app, output, full=True):
    env=os.environ.copy()
    for key in ("BESLE_CONFIG_FILE","BESLE_MAX_STEPS","BESLE_FRONT_AUDIT","BESLE_TRACE_ASSEMBLY"):
        env.pop(key, None)
    system=Path(env["SYSTEMROOT"]) / "System32"
    ps=system/"WindowsPowerShell"/"v1.0"
    env.update(PATH=os.pathsep.join(map(str,(system,system.parent,system/"Wbem",ps))),
               OPENBLAS_VERBOSE="2", OPENBLAS_CORETYPE="Sandybridge", OPENBLAS_NUM_THREADS="1",
               GOTO_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1",
               BESLE_STATIC_SOLVER="frontal", BESLE_FRONT_THREADS="3", GFORTRAN_UNBUFFERED_ALL="y")
    cmd=[system/"cmd.exe","/d","/c"]
    launcher=[ps/"powershell.exe","-NoProfile","-ExecutionPolicy","Bypass","-File",
              app/"run-besle.ps1","-Mode","Create","-NoPause","-OutputRoot"]
    output.mkdir(parents=True)
    host=inventory(app/"BESLE.exe",True)
    report=dict(host=host, generator_sha256=digest(app/"BESLE-General.exe"),
                backend="frontal", front_threads=3, cases={}, errors={})
    tests=[("multireg_tension",n) for n in (2,4,8)]
    if full:
        tests.append(("P3",8))
    for case,ranks in tests:
        name=f"{case}-{ranks}"
        dest=output/name
        dest.mkdir()
        config=env.copy()
        row=report["cases"][name]=dict(status="incomplete")
        start=time.monotonic()
        print("Installed static front:", name, flush=True)
        try:
            with TemporaryDirectory(prefix="besle-front-") as tmp:
                base=Path(tmp)
                execute(launcher+[base/"runs"],base,config,dest/"create.log",60)
                project,=(base/"runs").iterdir()
                if case=="P3":
                    row["inputs"]=general(project,dest,config,cmd)
                    config.update(BESLE_FRONT_AUDIT="1",BESLE_TRACE_ASSEMBLY="1")
                else:
                    inputs(project,case,ranks)
                try:
                    execute(cmd+["run-this-simulation.cmd"],project,config,
                            dest/"console.log", 4020 if case=="P3" else 180)
                finally:
                    for f in ("BESLE.nml","BESLE-used.nml","BESLE.log","cutoff.txt"):
                        if (project/f).is_file():
                            shutil.copyfile(project/f,dest/f)
                    if (project/"Results").is_dir():
                        shutil.copytree(project/"Results",dest/"Results")
                row["runtime"]=case_record(project,ranks,True,config)
                log=(project/"BESLE.log").read_text(encoding="utf-16")
                if (row["runtime"]["observed_kernels"]!=["Sandybridge"] or
                    row["runtime"]["nml"]["sha256"]!=digest(project/"BESLE-used.nml") or
                    f"Active MPI processes: {ranks}" not in log or "Static solver: frontal LU" not in log or
                    "Run completed successfully." not in (dest/"console.log").read_text(errors="replace")):
                    raise ValueError("Missing installed solver, input or execution evidence")
                if case=="P3":
                    audit(project,57,77760)
                    shutil.copyfile(project/"matrix.json",dest/"matrix.json")
                    # Keep both the original PowerShell transcript and the UTF-8 audit input.
                    (dest/"BESLE.log").rename(dest/"BESLE.utf16.log")
                    (dest/"BESLE.log").write_text(log,encoding="utf-8")
                    check_p3(dest)
                else:
                    row["metrics"]=metrics(case,project,ranks,True)
                    residuals=re.findall(r"FRONT residual 1\s+(\S+)",log)
                    if len(residuals)!=1 or not 0 <= float(residuals[0]) <= 1.e-10:
                        raise ValueError("Missing or invalid residual")
                    row["backward_error"]=float(residuals[0])
                row["status"]="passed"
        except (OSError, ValueError, subprocess.SubprocessError) as exc:
            row["status"]="failed"
            report["errors"][name]=str(exc)
            print("Installed front failure",name,str(exc)[-500:],flush=True)
        finally:
            row["seconds"]=time.monotonic()-start
            (output/"summary.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    if report["errors"] or digest(app/"BESLE.exe")!=host["binary"]["sha256"]:
        raise ValueError("Installed frontal checks failed. See the independent static-front summary.")


if __name__=="__main__":
    run(Path(os.environ["BESLE_TEST_INSTALL_DIR"]),Path("packaging-tests/static-front"))
