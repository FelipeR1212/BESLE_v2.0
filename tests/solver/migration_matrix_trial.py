"""Disposable first-step migration matrix. Never part of a distributed build."""
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys

BASE = '3342582616c78ac9d42b4309bcf4118552a743bf'
F90 = Path('BESLE_ROOT/src/Response_S_S.f90')
FORMS = ('inverse','direct','scaled-inverse','balanced')
GROUPS = ('fast','strict','current-inverse','current-ordered')
CASES = ('legacy','half','auto-blas')
LAB = """
SUBROUTINE lab_local(a,b,el)
    IMPLICIT NONE
    REAL(8), INTENT(INOUT) :: a(15,15),b(15,3)
    INTEGER, INTENT(IN) :: el
    REAL(8) :: scale,rows(15),work(15),col(15,1),result(15,1)
    INTEGER :: piv(15),info,i,rc
    INTEGER, SAVE :: count_lab=0,unit_lab
    CHARACTER(LEN=32), SAVE :: form_lab
    IF (count_lab==0) THEN
        CALL GET_ENVIRONMENT_VARIABLE('BESLE_LAB_FORM',form_lab,STATUS=rc)
        IF (rc/=0) ERROR STOP "Missing laboratory form"
        WRITE(*,'(A,A)') 'Local laboratory form ',TRIM(form_lab)
        OPEN(NEWUNIT=unit_lab,file="local.bin",form="unformatted",access="stream",status="new",action="write")
        WRITE(unit_lab) N_Geo_nodes2
    END IF
    count_lab=count_lab+1
    IF (el/=count_lab .OR. count_lab>480) ERROR STOP "Unexpected element order"
    WRITE(unit_lab) a,b
    SELECT CASE (form_lab)
    CASE ('balanced')
        CALL recover_balanced(a,b,el)
    CASE ('direct')
        CALL DGESV(15,3,a,15,piv,b,15,info)
        IF (info/=0) CALL recovery_error('Lab direct solve failed',el,info)
    CASE ('inverse','scaled-inverse')
        scale=1.d0
        IF (form_lab=='scaled-inverse') THEN
            scale=MAXVAL(ABS(a(1:6,7:15)))
            a(:,1:6)=a(:,1:6)*scale
            rows=MAXVAL(ABS(a),DIM=2)
            IF (ANY(rows<=0.d0)) ERROR STOP "Invalid scale"
            DO i=1,15
                a(i,:)=a(i,:)/rows(i)
                b(i,:)=b(i,:)/rows(i)
            END DO
        END IF
        CALL DGETRF(15,15,a,15,piv,info)
        IF (info/=0) CALL recovery_error('Lab inverse LU failed',el,info)
        work=0.d0
        CALL DGETRI(15,a,15,piv,work,15,info)
        IF (info/=0) CALL recovery_error('Lab inversion failed',el,info)
        DO i=1,3
            col(:,1)=b(:,i)
            result=MATMUL(a,col)
            b(:,i)=result(:,1)
        END DO
        b(1:6,:)=b(1:6,:)*scale
    CASE DEFAULT
        ERROR STOP "Unknown laboratory form"
    END SELECT
    WRITE(unit_lab) b
    IF (count_lab==480) CLOSE(unit_lab)
END SUBROUTINE lab_local
"""


def prepare():
    original = F90.read_text()
    call = 'CALL recover_balanced(Mat,node_rhs,el)'
    end = 'END MODULE Response_S_S'
    if original.count(call) != 1 or original.count(end) != 1:
        raise ValueError('Local source anchors')
    temp = original.replace(call,'CALL lab_local(Mat,node_rhs,el)').replace(end,LAB+'\n'+end)
    Path('stage/trial.f90').write_text(temp)


def plans():
    for group in GROUPS:
        yield group, 'stock'
        yield group, 'legacy'
        for form in FORMS:
            yield group, form


def run():
    from phase4 import ENV, ROOT, WIN, exe, mpi, monitor, out, write
    from runtime_inventory import identity, inventory
    host = inventory(exe, WIN)
    host['old_commit'] = subprocess.check_output(['git','-C','reference-phase2','rev-parse','HEAD'],text=True).strip()
    if host['old_commit'] != BASE:
        raise ValueError('Wrong historical revision')
    write(out/'host.json',host)
    stage = ROOT/'stage'
    shutil.copyfile(stage/'trial.f90',out/'trial.f90')
    old = (ROOT/'tests/solver/config/legacy.nml').read_text()
    new = (ROOT/'BESLE_ROOT/BESLE.nml').read_text()
    report = {}
    for case in CASES:
        for group, form in plans():
            old_solver = group in ('fast','strict')
            source = group if old_solver else 'current'
            build = source + ('-stock' if form == 'stock' else '-probe')
            program = stage/(build+exe.suffix)
            name = case+'/'+group+'/'+form
            dest = out/name
            for d in ('OOC','Results','Mesh/Box','Material/Data/Isotropic'):
                (dest/d).mkdir(parents=True)
            for f in ('Mesh/Box/Transient.dat', 'Material/Data/Isotropic/Material_9.dat'):
                shutil.copyfile(ROOT/'BESLE_ROOT'/f,dest/f)
            config = old if old_solver or case == 'legacy' else new
            if case != 'legacy':
                if config.count('1.0000000000000000d8') != 1:
                    raise ValueError('Invalid load')
                config = config.replace('1.0000000000000000d8','5.0000000000000000d7')
            (dest/'BESLE.nml').write_text(config,encoding='ascii')
            env = ENV.copy()
            env['BESLE_MAX_STEPS']='1'
            if case != 'auto-blas':
                env['OPENBLAS_CORETYPE']='Sandybridge'
            if group == 'current-inverse':
                env['BESLE_DRM_MASS']='inverse'
            if form == 'legacy' or form == 'stock' and group == 'current-inverse':
                env['BESLE_STRESS_RECOVERY']='legacy'
            if form in FORMS:
                env['BESLE_LAB_FORM']=form
            print('Starting',name,flush=True)
            r=monitor([mpi,'-n','2',program],dest,env,dest,program,180)
            log=(dest/'BESLE.log').read_text(errors='replace')
            kernels=re.findall(r'\bCore:\s*([\w-]+)',log)
            trace=dest/'local.bin'
            vtk=dest/'Results/Results_1.vtk'
            if (r['exit']!=0 or 'TOTAL PROCESSING TIME' not in log or 'MUMPS ERROR' in log
                or re.findall(r'Active MPI processes:\s*(\d+)',log)!=['2']
                or re.findall(r'STEP :\s*(\d+)',log)!=['1']
                or len(kernels)!=2 or len(set(kernels))!=1
                or (case!='auto-blas' and kernels[0]!='Sandybridge')
                or log.count('DRM mass ordered solve')!=(10 if group=='current-ordered' else 0)
                or set((dest/'Results').glob('*.vtk'))!={vtk}
                or trace.exists()!=(form in FORMS)
                or (trace.exists() and (trace.stat().st_size!=8*(9+480*315)
                    or 'Local laboratory form '+form not in log))):
                print(log[-750:])
                raise ValueError('Invalid diagnostic '+name)
            report[name]=dict(kernel=kernels[0],binary=identity(program),ranks=len(r['rank_modules']),
                              nml=identity(dest/'BESLE.nml'),vtk=identity(vtk),
                              trace=identity(trace) if trace.exists() else None)
            write(out/'report.json',report)


if __name__=='__main__':
    if os.getenv('GITHUB_ACTIONS')!='true' or os.getenv('GITHUB_REPOSITORY')!='FelipeR1212/BESLE_v2.0':
        raise SystemExit('Isolated CI only')
    if sys.argv[1:] == ['prepare']:
        prepare()
    elif sys.argv[1:] == ['run']:
        run()
    else:
        raise SystemExit('Expected prepare or run')
