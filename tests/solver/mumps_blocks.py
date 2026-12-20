"""Compare exact symbolic partitions of the same T3 matrix on isolated workers."""
import sys
from pathlib import Path

def transform(text,mode):
    before="            mumps_par%ICNTL(13) = nt-1"
    if text.count(before)!=1:
        raise ValueError("Expected a single small static root")
    options={
        "single":"mumps_par%ICNTL(15) = -N_total",
        "region":"mumps_par%ICNTL(15) = -(N_total/nreg)",
        "scotch":"mumps_par%ICNTL(7) = 3",
        "amd":"mumps_par%ICNTL(7) = 0",
    }
    return text.replace(before,before+"""
            mumps_par%ICNTL(6) = 0
            """+options[mode]+"""
            WRITE(*,'(A,2I8)') ' Trial ordering, block setting ',mumps_par%ICNTL(7),mumps_par%ICNTL(15)""")

def run(mode):
    from phase4 import inventory, exe, out, write, launch
    import os
    out.mkdir(parents=True)
    host=inventory(exe,True)
    host.update(mode=mode,logical_cpus=os.cpu_count())
    write(out/"host.json",host)
    result=launch("release-8",exe,8,"Sandybridge","",540)
    write(out/"report.json",{"release-8":result})
    if not result["completed"] or result["rank_traces"]!=8:
        raise SystemExit("Incomplete MPI run")

if __name__=="__main__":
    action,mode=sys.argv[1:]
    if action=="run":
        run(mode)
    else:
        src=Path("BESLE_ROOT/src/Module_Solver.f90")
        trial=transform(src.read_text(),mode)
        if action=="prepare":
            if Path("trial/pristine").read_bytes()!=src.read_bytes():
                raise ValueError("Need identical pristine backup")
            src.write_text(trial)
