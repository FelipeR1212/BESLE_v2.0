#!/usr/bin/env bash
# Linux only. Rebuild a disposable copy for symbolic estimates. Never
# substitute its output for a solve, link it into the installer or ship it.
set -euo pipefail
ranks=$1
case "$ranks" in 2|4|8) ;; *) exit 2 ;; esac
out="$PWD/validation/estimate"
mkdir -p "$out"
scratch=$(mktemp -d)
trap 'rm -rf "$scratch"' EXIT
git archive HEAD | tar -x -C "$scratch"
cp -r validation/p3/{Mesh,Material,BESLE.nml} "$scratch/"
cd "$scratch"
mkdir -p Results OOC
python3 - <<'PY'
from pathlib import Path
p = Path("BESLE_ROOT/src/Module_Solver.f90")
s = p.read_text()
key = "        mumps_par%JOB = 5"
assert s.count(key) == 1 and s.index("%JOB = 1") < s.index(key)
p.write_text(s.replace(key, """        IF (me.EQ.0) THEN
          WRITE(*,'(A,2(1X,I0))') ' MUMPS estimated in-core MB (maximum, sum):',mumps_par%INFOG(16:17)
        END IF
        mumps_par%JOB = -2
        CALL DMUMPS(mumps_par)
        IF (mumps_par%INFOG(1).LT.0) THEN
          CALL MUMPS_Abort(me,mumps_par%JOB,mumps_par%INFOG(1),mumps_par%INFOG(2))
        END IF
        IF (me.EQ.0) WRITE(*,*) 'P3 ANALYSIS ONLY. NO NUMERICAL SOLVE.'
        CALL MPI_FINALIZE(IERR)
        STOP"""))
PY
cp BESLE_ROOT/src/Module_Solver.f90 "$out/"
lib=/usr/lib/x86_64-linux-gnu
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_Fortran_COMPILER=mpifort -DBESLE_BUILD_AUXILIARIES=OFF \
  -DMUMPS_DMUMPS_LIBRARY="$lib/libdmumps_ptscotch.so" \
  -DMUMPS_COMMON_LIBRARY="$lib/libmumps_common_ptscotch.so"
cmake --build build --parallel 2
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export OMPI_MCA_rmaps_base_oversubscribe=1 GFORTRAN_UNBUFFERED_ALL=y
export BESLE_STATIC_SOLVER=mumps
unset BESLE_CONFIG_FILE BESLE_MAX_STEPS
{
  free -b
  df -B1 .
  sha256sum build/bin/BESLE BESLE.nml
  timeout --kill-after=30s 16m mpiexec -n "$ranks" build/bin/BESLE
} 2>&1 | tee "$out/analysis.log"
grep -q 'P3 ANALYSIS ONLY' "$out/analysis.log"
grep -q 'MUMPS estimated out-of-core MB' "$out/analysis.log"
