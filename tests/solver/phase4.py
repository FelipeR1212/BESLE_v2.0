"""Phase 4. Run from the repository root on an isolated test host with psutil.
Collect only this test binary's running processes. No changes to the installed product.
"""
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import time
import traceback

from installed_dispatch import half_input
from regression import metrics, inputs
from runtime_inventory import identity, inventory

WIN = os.name == "nt"
ROOT = Path.cwd()
ENV = os.environ.copy()
for key in ("BESLE_MAX_STEPS","BESLE_STATIC_SOLVER","BESLE_CONFIG_FILE","OPENBLAS_CORETYPE",
            "BESLE_TRACE_ASSEMBLY","MSMPI_DISABLE_SHM","BESLE_LAB_OPTION",
            "BESLE_STRESS_RECOVERY","BESLE_DRM_MASS"):
    ENV.pop(key,None)
ENV.update(OPENBLAS_VERBOSE="2", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
           GOTO_NUM_THREADS="1", MKL_NUM_THREADS="1", GFORTRAN_UNBUFFERED_ALL="y",
           OMPI_MCA_rmaps_base_oversubscribe="1")
if WIN:
    mpi=Path(os.environ["ProgramFiles"])/"Microsoft MPI/Bin/mpiexec.exe"
    lib=Path(ENV.get("LAB_UCRT",r"C:\msys64\ucrt64\bin"))
    ENV["PATH"]=str(lib)+os.pathsep+str(mpi.parent)+os.pathsep+ENV["PATH"]
else:
    mpi=Path(shutil.which("mpiexec")).resolve()
out=ROOT/"validation/lab"
exe=ROOT/("build/bin/BESLE.exe" if WIN else "build/bin/BESLE")
case="multireg_tension"


def write(path,obj):
    path.write_text(json.dumps(obj,indent=2,allow_nan=False)+"\n")


def monitor(cmd,cwd,env,dest,binary,timeout,console="BESLE.log",tracked=None):
    import psutil
    started=time.monotonic()
    detail={"binary":identity(binary),"samples":[],"modules":{},"rank_modules":{},
            "settings":{k:v for k,v in env.items() if k in ("GOTO_NUM_THREADS","MKL_NUM_THREADS",
             "OMP_NUM_THREADS","OPENBLAS_CORETYPE","OPENBLAS_NUM_THREADS","BESLE_LAB_OPTION",
             "BESLE_DRM_MASS","BESLE_STRESS_RECOVERY","MSMPI_PROGRESS_SPIN_LIMIT","MSMPI_DISABLE_SHM")}}
    seen={}
    target=os.path.normcase(str(binary.resolve()))
    stamp=0
    with (cwd/console).open("wb") as file:
        proc=subprocess.Popen(cmd,cwd=cwd,env=env,stdin=subprocess.DEVNULL,stdout=file,
                              stderr=subprocess.STDOUT)
        while proc.poll() is None:
            elapsed=time.monotonic()-started
            if elapsed>=timeout:
                detail["timeout"]=timeout
                if WIN:
                    subprocess.run(["taskkill","/T","/F","/PID",str(proc.pid)],timeout=20,check=False)
                for obj in seen.values():
                    try:
                        obj.kill()
                    except psutil.NoSuchProcess:
                        pass
                if proc.poll() is None:
                    proc.kill()
                proc.wait(timeout=15)
                break
            if elapsed>=stamp:
                stamp=elapsed+(5 if elapsed>5 else .55)
                samples={}
                for p in psutil.process_iter(["pid","name"]):
                    if (p.info["name"] or "").lower()!=binary.name.lower():
                        continue
                    try:
                        if os.path.normcase(str(Path(p.exe()).resolve()))!=target:
                            continue
                        seen[p.pid]=p
                        t=p.cpu_times()
                        samples[p.pid]=[round(t.user+t.system,3),p.memory_info().rss]
                        if p.pid not in detail["rank_modules"]:
                            selected=[]
                            for mm in p.memory_maps():
                                path=Path(mm.path)
                                if tracked is None:
                                    keep = re.search("msmpi|libmpi[.]|openblas|mumps|scalapack|gfortran|libgomp",
                                                     path.name,re.I)
                                else:
                                    keep = path.name.lower() in tracked
                                if keep and path.is_file():
                                    key=str(path.resolve())
                                    if key not in detail["modules"]:
                                        detail["modules"][key]=identity(path)
                                    selected.append(key)
                            if any("blas" in k.lower() for k in selected) and any(
                                    "mpi" in Path(k).name.lower() for k in selected):
                                detail["rank_modules"][p.pid]=sorted(set(selected))
                    except (psutil.Error,OSError):
                        continue
                detail["samples"].append([round(elapsed,2),samples])
                write(dest/"runtime.json",detail)
            time.sleep(.12)
    detail.update(seconds=round(time.monotonic()-started,3),exit=proc.returncode)
    write(dest/"runtime.json",detail)
    return detail


def launch(label,program,ranks,blas,option="",limit=300,transient=False,tcp=False):
    dest=out/label
    dest.mkdir(parents=True)
    env=ENV.copy()
    if blas:
        env["OPENBLAS_CORETYPE"]=blas
    if option:
        env["BESLE_LAB_OPTION"]=option
    if tcp:
        env["MSMPI_DISABLE_SHM"]="1"
    for d in ["OOC","Results","Mesh/Box","Material/Data/Isotropic"]:
        (dest/d).mkdir(parents=True)
    files=["Mesh/Box/Transient.dat","Material/Data/Isotropic/Material_9.dat"] if transient else [
        "Mesh/Box/Input_data.dat","Material/Data/Isotropic/Material_7.dat"]
    for k in files:
        shutil.copyfile(ROOT/"BESLE_ROOT"/k,dest/k)
    if transient:
        (dest/"BESLE.nml").write_text(half_input((ROOT/"BESLE_ROOT/BESLE.nml").read_text(),ranks))
    else:
        inputs(dest,case,ranks)
    print("Starting",label,flush=True)
    info=monitor([mpi,"-n",str(ranks),program],dest,env,dest,program,limit)
    log=(dest/"BESLE.log").read_text(errors="replace")
    actual=sorted(set(re.findall(r"\bCore:\s*([A-Za-z0-9_-]+)",log)))
    steps=200 if transient else 1
    results=sorted((dest/"Results").glob("*.vtk"))
    ok=(info["exit"]==0 and "timeout" not in info and len(actual)==1 and
        (not blas or actual==[blas]) and len(results)==steps and
        "TOTAL PROCESSING TIME" in log and "MUMPS ERROR" not in log and
        f"Active MPI processes: {ranks}\n" in log and
        [int(k) for k in re.findall(r"STEP :\s*(\d+)",log)]==list(range(1,steps+1)))
    result=dict(completed=ok,seconds=info["seconds"],exit=info["exit"],kernels=actual,
                ranks=ranks,rank_traces=len(info["rank_modules"]),vtk=[identity(k) for k in results])
    if ok and not transient:
        result.update(metrics(case,dest,ranks,False))
    print(label,ok,info["seconds"],actual,len(info["rank_modules"]),flush=True)
    if not ok:
        print(log[-650:],flush=True)
    return result


def run(suite):
    out.mkdir(parents=True,exist_ok=True)
    h=inventory(exe,WIN)
    h.update(logical_cpus=os.cpu_count(),suite=suite)
    write(out/"host.json",h)
    for d in ("build","build-fast"):
        f=ROOT/d/"compile_commands.json"
        if f.exists():
            shutil.copy(f,out/(d+".json"))
    tests=[]
    fixed="Sandybridge"
    if suite=="p0":
        # Reproduce the original dispatch experiment independently of current defaults.
        ENV.update(BESLE_STRESS_RECOVERY="legacy", BESLE_DRM_MASS="inverse")
        fast=ROOT/"build-fast/bin"/exe.name
        for arithmetic,prog in [("strict",exe),("fast",fast)]:
            for mode,core in (("fixed",fixed),("auto",None)):
                tests.append((arithmetic+"-"+mode,prog,2,core,"",430,True))
        tests.append(("repeat",exe,2,fixed,"",430,True))
    elif suite=="multi":
        lab=ROOT/"trial"/exe.name
        for n in (2,4):
            tests.append(("release-"+str(n),exe,n,fixed))
        if WIN:
            for key in ("host","amd","default","pord"):
                tests.append(("lab-"+key,lab,8,fixed,key,100))
            tests.append(("lab-tcp",lab,8,fixed,"default",110,False,True))
        tests.append(("release-8",exe,8,fixed,"",160))
    else:
        raise ValueError(suite)
    report={}
    for args in tests:
        try:
            report[args[0]]=launch(*args)
        except Exception:
            report[args[0]]=dict(completed=False,error=traceback.format_exc())
            traceback.print_exc()
        write(out/"report.json",report)
    if any(not d["completed"] or d["ranks"]!=d["rank_traces"] for d in report.values()):
        raise SystemExit("Incomplete trial or library trace. Inspect report.json.")


if __name__=="__main__":
    run(sys.argv[1])
