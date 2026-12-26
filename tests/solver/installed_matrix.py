"""Run installed P0 and three-region diagnostics on isolated Windows test machines."""
import json
import os
from pathlib import Path
import re
from shutil import copyfile
import subprocess
import sys
from tempfile import TemporaryDirectory
import traceback

from phase4 import ENV, monitor, write, mpi
from runtime_inventory import inventory, identity
from installed_dispatch import half_input
from regression import inputs, metrics


def run(app, ranks):
    exe=app/"BESLE.exe"
    out=Path("validation/installed").resolve()
    out.mkdir(parents=True, exist_ok=True)
    host=inventory(exe,True)
    write(out/"host.json",host)
    dlls={d["name"].lower():d["sha256"] for d in host["packaged_dlls"]}
    dlls["msmpi.dll"]=host["msmpi"]["sha256"]
    system=Path(os.environ["SystemRoot"])/"System32"
    ps=system/"WindowsPowerShell/v1.0"
    env=ENV.copy()
    env["PATH"]=os.pathsep.join(map(str,[system,system.parent,system/"Wbem",ps]))
    # Do not select a kernel, solver or thread count on behalf of a generated CMD.
    for name in ["OPENBLAS_VERBOSE","OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS",
                 "GOTO_NUM_THREADS","GFORTRAN_UNBUFFERED_ALL","MSMPI_PROGRESS_SPIN_LIMIT"]:
        env.pop(name,None)
    summary={}
    for label in ("three-standard","three-fixed","p0-fixed","p0-standard"):
        if label=="p0-standard" and ranks!=2:
            continue
        dest=out/label
        dest.mkdir()
        fixed=label.endswith("fixed")
        p0=label.startswith("p0-")
        cmd="run-reproducible.cmd" if fixed else "run-this-simulation.cmd"
        count=200 if p0 else 1
        print("Starting",ranks,label,flush=True)
        try:
            with TemporaryDirectory(prefix="BESLE run ") as tmp:
                root=Path(tmp)/"Projects"
                subprocess.run([ps/"powershell.exe","-NoProfile","-ExecutionPolicy","Bypass",
                    "-File",app/"run-besle.ps1","-Mode","Create","-OutputRoot",root,"-NoPause"],
                    check=True,timeout=90,stdin=subprocess.DEVNULL,env=env)
                folder,=root.iterdir()
                config=folder/"BESLE.nml"
                if p0:
                    config.write_text(half_input(config.read_text(),ranks))
                else:
                    inputs(folder,"multireg_tension",ranks)
                copyfile(folder/cmd,dest/(cmd+".txt"))
                copyfile(config,dest/config.name)
                data=[]
                for rel in (("Mesh/Box/Transient.dat","Material/Data/Isotropic/Material_9.dat") if p0 else
                            ("Mesh/Box/Input_data.dat","Material/Data/Isotropic/Material_7.dat")):
                    data.append(identity(folder/rel))
                    copyfile(folder/rel,dest/Path(rel).name)
                try:
                    info=monitor([system/"cmd.exe","/d","/c",cmd],folder,env,dest,exe,
                                 1080 if p0 else 540,"console.log")
                finally:
                    for file in [folder/"BESLE.log",folder/"BESLE-used.nml",folder/"console.log",
                                 *(folder/"Results").glob("*")]:
                        if file.is_file() and file.suffix.lower() in (".nml",".log",".json",".txt",".vtk"):
                            copyfile(file,dest/file.name)
                if info["exit"] or "timeout" in info:
                    raise ValueError("CMD failed or timed out")
                profile=json.loads((dest/"numerical-profile.json").read_text())
                params=(dest/"run_parameters.txt").read_text()
                log=(dest/"BESLE.log").read_text(encoding="utf-16")
                if (len(info["rank_modules"])!=ranks or profile["mpi_processes"]!=ranks or
                    len(profile["observed_kernels"])!=1 or profile["frontal_lu"] or
                    profile["profile"]!=("Reproducible" if fixed else "Standard") or
                    (fixed and profile["observed_kernels"]!=["Sandybridge"]) or
                    profile["stress_recovery"]!=("balanced" if p0 else "legacy") or
                    ("Stress recovery: balanced DGESV" in log)!=p0 or
                    profile["executable_sha256"].lower()!=host["binary"]["sha256"] or
                    profile["openblas_sha256"].lower()!=dlls["libopenblas.dll"] or
                    config.read_bytes()!=(dest/"BESLE-used.nml").read_bytes() or
                    "TOTAL PROCESSING TIME" not in log or "BESLE ABORTED" in log or "MUMPS ERROR" in log or
                    f"Active MPI processes: {ranks}\n" not in params or f"Steps scheduled: {count}\n" not in params or
                    len(list(dest.glob("*.vtk")))!=count or
                    [int(k) for k in re.findall(r"STEP :\s*(\d+)",log)]!=list(range(1,count+1))):
                    raise ValueError("Incomplete run or inconsistent profile")
                if not p0 and ranks>4:
                    if (not profile["scotch_requested"] or "Ordering based on SCOTCH" not in log or
                        not re.search(r"Number of split nodes\s*=\s*0\b",log)):
                        raise ValueError("Expected an unsplit SCOTCH tree for T3")
                expected_regions=10 if p0 else 0
                if (profile["drm_mass_solves"]!=expected_regions or
                    profile["drm_ordered_solves"]!=expected_regions or
                    log.count("DRM mass ordered solve, n=432 region=")!=expected_regions):
                    raise ValueError("Unexpected regional mass calculation")
                expected_block=p0 and fixed and ranks>4 and ranks>profile["local_cpus"]
                if (profile["transient_single_block"]!=expected_block or
                    log.count("MUMPS shared CPU transient, single block of size 4320")!=int(expected_block) or
                    profile["transient_reuses"]!=(count-1)*int(expected_block) or
                    log.count("Reuse transient LU factors")!=(count-1)*int(expected_block) or
                    log.count("Initialize an instance of the package")!=(1 if expected_block else count) or
                    log.count("Solution has been assembled on the host.")!=count):
                    raise ValueError("Unexpected transient partition")
                for libs in info["rank_modules"].values():
                    loaded={Path(key).name.lower():info["modules"][key]["sha256"] for key in libs}
                    if (not {"msmpi.dll","libopenblas.dll"} <= loaded.keys() or
                        any(v!=dlls[k] for k,v in loaded.items() if k in dlls)):
                        raise ValueError("Loaded runtime does not match the installed runtime")
                checks={} if p0 else metrics("multireg_tension",folder,ranks,True)
                summary[label]=dict(complete=True,steps=count,metrics=checks,inputs=data,
                                    kernel=profile["observed_kernels"],seconds=info["seconds"])
        except Exception:
            summary[label]=dict(complete=False,error=traceback.format_exc())
            traceback.print_exc()
            # An unsuccessful MPI cleanup can contaminate the next trace.
            write(out/"summary.json",summary)
            raise
        write(out/"summary.json",summary)
    if not all(item["complete"] for item in summary.values()):
        raise SystemExit("Review failed runs in summary.json")


    from controlled_cases import collect_paired
    collect_paired(out,app,env,ranks)
    if (os.getenv("HOST_KIND") == "github-hosted" and os.getenv("GITHUB_ACTIONS") == "true"
            and os.getenv("GITHUB_REPOSITORY") == "FelipeR1212/BESLE_v2.0"):
        from installed_coverage import unavailable_scratch
        unavailable_scratch(app, ranks, out / "error-path", env)

if __name__=="__main__":
    run(Path(sys.argv[1]),int(sys.argv[2]))
