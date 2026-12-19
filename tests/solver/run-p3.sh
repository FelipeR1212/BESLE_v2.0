#!/usr/bin/env bash
# Full, unmodified General example. Run from a clean repository root.
set -euo pipefail
unset BESLE_CONFIG_FILE BESLE_MAX_STEPS
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export OMPI_MCA_rmaps_base_oversubscribe=1 GFORTRAN_UNBUFFERED_ALL=y
mpi=${MPIEXEC:-mpiexec}
bin="$PWD/build/bin"
suffix=""
if [[ -f "$bin/BESLE.exe" ]]; then suffix=".exe"; fi
out="$PWD/validation/p3"
test ! -e "$out"
mkdir -p "$out/"{OOC,Results,Mesh/General/Meshes/DAT,Mesh/General/BCs/BCs_DAT,Material/Data/Others/Composite}
cp tests/solver/config/P3.nml "$out/BESLE.nml"
cp BESLE_ROOT/Material/Data/Others/Composite/*.dat "$out/Material/Data/Others/Composite/"
cp BESLE_ROOT/Mesh/General/General.nml "$out/Mesh/General/"
cp -R BESLE_ROOT/Mesh/General/Meshes/Obj "$out/Mesh/General/Meshes/"
cp -R BESLE_ROOT/Mesh/General/BCs/BCs_Obj "$out/Mesh/General/BCs/"
(
  cd "$out/Mesh/General"
  "$bin/BESLE-General$suffix" | tee General.log
  cd ../..
  sha256sum "$bin/BESLE$suffix" "$bin/BESLE-General$suffix" > binaries.sha256
  "$mpi" -n 8 "$bin/solver-probe$suffix" p3 | tee inputs.log
  grep -q 'PASS: P3 inputs' inputs.log
  export BESLE_STATIC_SOLVER=${BESLE_STATIC_SOLVER:-frontal}
  export BESLE_FRONT_THREADS=${BESLE_FRONT_THREADS:-3}
  if [[ "$BESLE_STATIC_SOLVER" == frontal ]]; then export BESLE_FRONT_AUDIT=1; fi
  BESLE_TRACE_ASSEMBLY=1 "$mpi" -n 8 "$bin/BESLE$suffix" 2>&1 | tee BESLE.log
)
if [[ -e "$out/OOC/original.bin" ]]; then
  python3 tests/solver/audit_front.py "$out" 57 77760
fi
python3 tests/solver/check_p3.py "$out"
