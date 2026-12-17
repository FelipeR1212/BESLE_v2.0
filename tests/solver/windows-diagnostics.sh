#!/usr/bin/env bash
# Optional native controls after a failed Windows test. Keep every log separate.
# Never substitute these builds or results for a failed acceptance run.
set -euo pipefail
root="$PWD"
out="$root/validation/solver/diagnostics"
mpi="/c/Program Files/Microsoft MPI/Bin/mpiexec.exe"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BESLE_MAX_STEPS=1
mkdir -p "$out"
run_control() {
  local name="$1" exe="$2" config="$3" status=0
  local dir="$out/$name"
  mkdir -p "$dir/"{OOC,Results,Mesh/Box,Material/Data/Isotropic}
  cp BESLE_ROOT/Mesh/Box/Transient.dat "$dir/Mesh/Box/"
  cp BESLE_ROOT/Material/Data/Isotropic/Material_9.dat "$dir/Material/Data/Isotropic/"
  cp "$config" "$dir/BESLE.nml"
  (cd "$dir" && "$mpi" -n 2 "$exe" > BESLE.log 2>&1) || status=$?
  echo "Control $name exit $status" | tee -a "$out/status.txt"
  tail -18 "$dir/BESLE.log"
}
run_control phase2 "$root/build-phase2/bin/BESLE.exe" tests/solver/config/legacy.nml
run_control release "$root/build/bin/BESLE.exe" BESLE_ROOT/BESLE.nml
(unset OPENBLAS_CORETYPE; run_control automatic "$root/build/bin/BESLE.exe" BESLE_ROOT/BESLE.nml)

# Build only in a temporary checkout, leaving the release sources untouched.
scratch="$(mktemp -d)"
git archive HEAD | tar -xf - -C "$scratch"
configure_control() {
  cmake -S "$scratch" -B "$scratch/$1" -G Ninja -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_Fortran_COMPILER=/ucrt64/bin/mpifort.exe -DCMAKE_PREFIX_PATH=/ucrt64 \
    -DBESLE_BUILD_AUXILIARIES=OFF "${@:2}"
  cmake --build "$scratch/$1" --parallel 2 --target BESLE
  run_control "$1" "$scratch/$1/bin/BESLE.exe" BESLE_ROOT/BESLE.nml
}
configure_control bounds -DCMAKE_Fortran_FLAGS="-fcheck=bounds -g -fbacktrace"
sed -i 's/Out_of_core=1/Out_of_core=0/' "$scratch/BESLE_ROOT/src/Global_variables.f90"
configure_control in-core
