"""Paired stock and scaled local 15x15 solves, restricted to disposable builds."""
import json
import shutil
from pathlib import Path
import sys

def patch(source):
    def add(a,b):
        nonlocal source
        if source.count(a)!=1:
            raise ValueError(a)
        source=source.replace(a,b)
    add("    REAL(8) :: trac(3), sigma_el(3,6)", """    REAL(8) :: trac(3), sigma_el(3,6)
    REAL(8) :: original(15,15), raw(15,3), previous(15,3), balanced(15,15), rhs3(15,3)
    REAL(8) :: modulus, divs(15)
    INTEGER :: piv3(15), err3, unit4
    REAL(8),SAVE :: ref4(6,15)
    INTEGER,SAVE :: samples4=0""")
    add("    CALL DGETRF(M, N1, Mat, LDA, IPIV, INFO)","""    original=Mat
    CALL DGETRF(M, N1, Mat, LDA, IPIV, INFO)
    IF (INFO/=0) ERROR STOP "Baseline DGETRF" """)
    add("        x_el_aux = MATMUL(Mat,vec)","""        x_el_aux = MATMUL(Mat,vec)
        previous(:,i)=x_el_aux(:,1)
        raw(:,i)=vec(:,1)""")
    add("END SUBROUTINE gradient_u","""    ! The first six unknowns have stress units. Normalize them by a
    ! scalar stiffness and normalize every row without changing the equations.
    modulus=MAXVAL(ABS(original(1:6,7:15)))
    IF (.NOT.(modulus>0.d0)) ERROR STOP "Invalid stiffness"
    balanced=original
    balanced(:,1:6)=balanced(:,1:6)*modulus
    divs=MAXVAL(ABS(balanced),DIM=2)
    IF (ANY(divs<=0.d0)) ERROR STOP "Zero row"
    DO i=1,15
        balanced(i,:)=balanced(i,:)/divs(i)
        rhs3(i,:)=raw(i,:)/divs(i)
    END DO
    CALL DGESV(15,3,balanced,15,piv3,rhs3,15,err3)
    IF (err3/=0) ERROR STOP "Probe DGESV"
    rhs3(1:6,:)=rhs3(1:6,:)*modulus
    ! Save enough to reconstruct each element system from the logged inputs.
    ! The ten P0 regions must all use the same isotropic stiffness.
    IF (samples4==0) THEN
        OPEN(94,file="recovery.bin",form="unformatted",access="stream",status="replace",action="write")
        ref4=original(1:6,:)
        WRITE(94) ref4,N_Geo_nodes2
    ELSE IF (ANY(ref4/=original(1:6,:))) THEN
        ERROR STOP 'Variable material in constant-stiffness trace'
    END IF
    samples4=samples4+1
    WRITE(94) original(7:15,:),raw(7:15,:),previous,rhs3
    IF (MOD(samples4,480)==0) FLUSH(94)
    sigma_el=TRANSPOSE(rhs3(1:6,:))
    grad_u_el=TRANSPOSE(rhs3(7:15,:))
END SUBROUTINE gradient_u""")
    return source


if __name__=="__main__":
    path=Path("BESLE_ROOT/src/Response_S_S.f90")
    if sys.argv[1]=="check":
        print(len(patch(path.read_text())))
    elif sys.argv[1]=="prepare":
        if Path("trial/pristine").read_bytes()!=path.read_bytes():
            raise ValueError("Need an unchanged backup")
        path.write_text(patch(path.read_text()))
    elif sys.argv[1]=="run":
        from phase4 import ENV, exe, out, launch, inventory, write
        # The probe instruments the original inversion, then solves the same systems.
        ENV.update(BESLE_STRESS_RECOVERY="legacy", BESLE_DRM_MASS="inverse")
        out.mkdir(parents=True)
        h=inventory(exe,exe.suffix==".exe")
        write(out/"host.json",h)
        shutil.copyfile('build/compile_commands.json',out/'build.json')
        report={}
        for name,prog in (("strict-fixed",exe),("balanced-fixed",Path("trial").resolve()/exe.name)):
            report[name]=launch(name,prog,2,"Sandybridge","",420,True)
            write(out/"report.json",report)
            if not report[name]["completed"]:
                raise SystemExit("Incomplete run")
        f=out/"balanced-fixed/recovery.bin"
        if f.stat().st_size!=8*(99+480*200*(135+27+90)):
            raise ValueError("Wrong number of element systems")
