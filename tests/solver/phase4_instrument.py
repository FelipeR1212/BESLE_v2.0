"""Create a split JOB=1,2,3 diagnostic in a disposable CI checkout only."""
from pathlib import Path
import sys

def instrument(text):
    def sub(key, val):
        nonlocal text
        if text.count(key)!=1:
            raise ValueError(key)
        text=text.replace(key,val)
    sub("      t1 = MPI_Wtime();","""      CHARACTER(LEN=24) :: lab_option
      CALL GET_ENVIRONMENT_VARIABLE('BESLE_LAB_OPTION',lab_option)
      t1 = MPI_Wtime();""")
    sub("      mumps_par%PAR = 0","""      mumps_par%PAR = 0
      IF (lab_option=='host') mumps_par%PAR=1""")
    sub("        mumps_par%ICNTL(14) = 50","""        mumps_par%ICNTL(14) = 50
        IF (lab_option=='host') THEN
          mumps_par%NNZ_loc=0
          ALLOCATE(mumps_par%IRN_loc(1),mumps_par%JCN_loc(1),mumps_par%A_loc(1))
        END IF
        IF (lab_option=='amd') mumps_par%ICNTL(7)=0
        IF (lab_option=='pord') mumps_par%ICNTL(7)=4
        WRITE(*,*) 'LAB variant ',lab_option""")
    sub("      mumps_par%JOB = 6", """      DO j=1,2
        mumps_par%JOB=j
        WRITE(*,'(A,3(1X,I0),F14.5)') 'LAB enter rank job par',me,j,mumps_par%PAR,MPI_Wtime()-t1
        FLUSH(6)
        CALL DMUMPS(mumps_par)
        WRITE(*,'(A,3(1X,I0),F14.5)') 'LAB leave rank job status',me,j,mumps_par%INFOG(1),MPI_Wtime()-t1
        FLUSH(6)
        IF (mumps_par%INFOG(1).LT.0) THEN
          CALL MUMPS_Abort(me,j,mumps_par%INFOG(1),mumps_par%INFOG(2))
        END IF
      END DO
      mumps_par%JOB = 3""")
    sub("\t  IF (me/=0) THEN\n\t  \tDEALLOCATE( mumps_par%IRN_loc )",
        "      IF (me/=0 .OR. lab_option=='host') THEN\n\t  \tDEALLOCATE( mumps_par%IRN_loc )")
    return text

if __name__=="__main__":
    p=Path("BESLE_ROOT/src/Module_Solver.f90")
    if sys.argv[1]=="--ci-copy":
        if not Path("trial").is_dir() or not Path("trial/pristine").read_bytes()==p.read_bytes():
            raise ValueError("Need a pristine backup in trial")
        p.write_text(instrument(p.read_text()))
    else:
        print(len(instrument(p.read_text())))
