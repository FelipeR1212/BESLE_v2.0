"""One three-region run per machine. Use verified installed files without editing them."""
import os
from pathlib import Path
import sys
import phase4 as lab

def run(app, mode):
    lab.out=Path("validation/installed").resolve()
    binary=app/"BESLE.exe"
    host=lab.inventory(binary,True)
    host.update(mode=mode,logical_cpus=os.cpu_count())
    lab.write(lab.out/"host.json",host)
    env=lab.ENV
    env["PATH"]=os.pathsep.join([str(lab.mpi.parent),os.environ["PATH"]])
    env["MSMPI_PROGRESS_SPIN_LIMIT"]="1" if mode=="spin" else "16"
    args=["-priority", "2" if mode=="tcp" else "1"]
    args+=["-env","MSMPI_PROGRESS_SPIN_LIMIT",env["MSMPI_PROGRESS_SPIN_LIMIT"]]
    if "tcp" in mode:
        args+=["-env","MSMPI_DISABLE_SHM","1"]
    # Only this process launches the test, with exactly eight MPI ranks.
    monitor=lab.monitor
    def timed(cmd,cwd,env,dest,binary,timeout):
        cmd=[cmd[0],*args,*cmd[1:]]
        lab.write(dest/"command.json",list(map(str,cmd)))
        return monitor(cmd,cwd,env,dest,binary,timeout)
    lab.monitor=timed
    result=lab.launch("release-8",binary,8,"Sandybridge","",540,False,"tcp" in mode)
    lab.write(lab.out/"report.json",{"release-8":result})
    if not result["completed"] or result["rank_traces"]!=8:
        raise SystemExit("8-process MS-MPI run was incomplete")

if __name__=="__main__":
    run(Path(sys.argv[1]),sys.argv[2])
