"""Compare two ways to assemble the regional transient mass term in CI.
Only a disposable checkout may be instrumented. No distribution is built here.
The governing identity is M F = G That - H Uhat. Keep all input files fixed.
"""
import hashlib
import os
from pathlib import Path
import re
import shutil
import sys

from field_trace import apply_once


def prepare():
    root=Path("BESLE_ROOT/src")
    dr,hg=root/"DRM.f90",root/"Comp_H_G.f90"
    for file in (dr,hg):
        if file.read_bytes()!=(Path("trial")/file.name).read_bytes():
            raise ValueError("The CI checkout has changed")
    guard="        ! In direct mode the host transfers F itself to the caller."
    d=apply_once(dr.read_text(),guard,
        "        IF (sub_me==0) CALL trial_capture(F_reg,'F',reg)\n"+guard)
    pos="LOGICAL FUNCTION direct_mass_enabled(order,ordered)"
    d=apply_once(d,pos,
        """SUBROUTINE trial_capture(values,label,region)
    IMPLICIT NONE
    REAL(8),INTENT(IN) :: values(:,:)
    INTEGER,INTENT(IN) :: region
    CHARACTER(*),INTENT(IN) :: label
    INTEGER :: u
    CHARACTER(36) :: name
    WRITE(name,'(A,I2.2,A)') 'trial-'//label,region,'.raw'
    OPEN(NEWUNIT=u,FILE=TRIM(name),ACCESS='stream',FORM='unformatted',STATUS='replace')
    WRITE(u) values
    CLOSE(u)
END SUBROUTINE trial_capture

"""+pos)
    begin="            IF (solve_mass) THEN"
    end="                DEALLOCATE(E_reg)"
    g=apply_once(hg.read_text(),begin,"            IF (me==0) CALL trial_capture(GT_reg,'R',i)\n"+begin)
    g=apply_once(g,end,"                CALL trial_capture(M_reg,'M',i)\n"+end)
    # Hold both upstream products fixed across the inverse and solve cases.
    for target in ("GT_reg", "HU_reg"):
        g=apply_once(g, target+",solve_mass)", target+",.TRUE.)")
    dr.write_text(d)
    hg.write_text(g)


def run():
    from phase4 import ENV, mpi, exe, monitor, inventory, write, ROOT, out
    from regression import BIG, inputs, metrics
    from runtime_inventory import identity
    out.mkdir(parents=True)
    write(out/"host.json",inventory(exe,os.name=="nt"))
    shutil.copyfile("build/compile_commands.json",out/"build.json")
    report={}
    for mode in ("control","direct"):
        d=out/mode
        for name in ("Mesh/Box","Material/Data/Isotropic","Results","OOC"):
            (d/name).mkdir(parents=True)
        mat="Material/Data/Isotropic/Material_9.dat"
        shutil.copyfile(ROOT/"BESLE_ROOT"/mat,d/mat)
        inputs(d,BIG,8)
        env=ENV.copy()
        env.pop("BESLE_LOCAL_SHARED_CPU",None)
        env.update(BESLE_STRESS_RECOVERY="balanced",OPENBLAS_CORETYPE="Sandybridge",BESLE_DRM_MASS="solve" if mode=="direct" else "inverse")
        info=monitor([mpi,"-n","8",exe],d,env,d,exe,720)
        log=(d/"BESLE.log").read_text(errors="replace")
        if (info["exit"] or "timeout" in info or len(info["rank_modules"])!=8 or
                set(re.findall(r"\bCore:\s*([A-Za-z0-9_-]+)",log))!={"Sandybridge"} or
                log.count("DRM mass transpose solve, n=1728")!=(10 if mode=="direct" else 0) or
                "Stress recovery: balanced DGESV" not in log):
            raise ValueError("Incomplete run or inconsistent runtime")
        summary=report[mode]=dict(seconds=info["seconds"],metrics=metrics(BIG,d,8,False),matrices={},
                                  inputs={s:identity(d/s)["sha256"] for s in ("BESLE.nml",mat,"Mesh/Box/Bar.dat")})
        for region in range(1,11):
            for label in "FRM":
                key=f"{label}{region:02d}"
                file=d/("trial-"+key+".raw")
                data=file.read_bytes()
                if len(data)!=1728*1728*8:
                    raise ValueError(key)
                summary["matrices"][key]=hashlib.sha256(data).hexdigest()
                # A regular sample of whole columns for the inter-host diagnostic.
                # Keep every entry of the first region to evaluate the backward error.
                stride=8*1728
                sample=data if region==1 else b"".join(data[i:i+stride] for i in range(0,len(data),stride*64))
                (d/(key+".bin")).write_bytes(sample)
                file.unlink()
        write(out/"report.json",report)
    if report["control"]["inputs"]!=report["direct"]["inputs"]:
        raise ValueError("Different fixtures")
    for key,h in report["control"]["matrices"].items():
        if key[0]!="M" and h!=report["direct"]["matrices"][key]:
            raise ValueError("Upstream change: "+key)


if __name__=="__main__":
    {"prepare":prepare,"run":run}[sys.argv[1]]()
