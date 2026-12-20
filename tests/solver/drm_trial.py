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
    d=apply_once(dr.read_text(),"        CALL Inv_matrix_i(F_reg,E_reg,sub_me,sub_nt,NEWCOMM)",
        """        IF (sub_me==0) CALL trial_capture(F_reg,'F',reg)
        IF (trial_direct()) THEN
            IF (sub_me==0) E_reg=F_reg
        ELSE
            CALL Inv_matrix_i(F_reg,E_reg,sub_me,sub_nt,NEWCOMM)
        END IF""")
    d=apply_once(d,"SUBROUTINE compute_Uhat_E(nt,me,Uhat_reg,E_reg,That_reg,reg,C, &",
        """LOGICAL FUNCTION trial_direct()
    IMPLICIT NONE
    CHARACTER(12) :: how
    CALL GET_ENVIRONMENT_VARIABLE('BESLE_DRM_TEST',how)
    trial_direct=how=='direct'
END FUNCTION trial_direct

SUBROUTINE trial_capture(values,label,region)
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

SUBROUTINE trial_mass(f,r,m)
    IMPLICIT NONE
    REAL(8),INTENT(INOUT) :: f(:,:)
    REAL(8),INTENT(IN) :: r(:,:)
    REAL(8),INTENT(OUT) :: m(:,:)
    INTEGER :: n,info
    INTEGER,ALLOCATABLE :: piv(:)
    n=SIZE(f,1)
    IF (SIZE(f,2)/=n .OR. ANY(SHAPE(r)/=SHAPE(f)) .OR. ANY(SHAPE(m)/=SHAPE(f))) ERROR STOP 80
    ALLOCATE(piv(n))
    m=TRANSPOSE(r)
    CALL DGETRF(n,n,f,n,piv,info)
    IF (info/=0) ERROR STOP 81
    CALL DGETRS('T',n,n,f,n,piv,m,n,info)
    IF (info/=0) ERROR STOP 82
    m=TRANSPOSE(m)
    WRITE(*,'(A,I0)') ' DRM trial transpose solve, n=',n
END SUBROUTINE trial_mass

SUBROUTINE compute_Uhat_E(nt,me,Uhat_reg,E_reg,That_reg,reg,C, &""")
    g=apply_once(hg.read_text(),"            CALL Matmul_parallel2(nt,me,GT_reg,E_reg,M_reg)",
        """            IF (me==0) CALL trial_capture(GT_reg,'R',i)
            IF (trial_direct()) THEN
                IF (me==0) CALL trial_mass(E_reg,GT_reg,M_reg)
            ELSE
                CALL Matmul_parallel2(nt,me,GT_reg,E_reg,M_reg)
            END IF
            IF (me==0) CALL trial_capture(M_reg,'M',i)""")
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
        env.update(BESLE_STRESS_RECOVERY="balanced",OPENBLAS_CORETYPE="Sandybridge",BESLE_DRM_TEST=mode)
        info=monitor([mpi,"-n","8",exe],d,env,d,exe,720)
        log=(d/"BESLE.log").read_text(errors="replace")
        if (info["exit"] or "timeout" in info or len(info["rank_modules"])!=8 or
                set(re.findall(r"\bCore:\s*([A-Za-z0-9_-]+)",log))!={"Sandybridge"} or
                log.count("DRM trial transpose solve, n=1728")!=(10 if mode=="direct" else 0) or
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
