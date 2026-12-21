#!/usr/bin/env bash
# Run from the repository root in Bash or MSYS2 UCRT64, on a fresh build.
set -euo pipefail
mpi=${MPIEXEC:-mpiexec}
bin="$PWD/build/bin"
suffix=""
if [[ -f "$bin/BESLE.exe" ]]; then suffix=".exe"; fi
root="$PWD"
out="$PWD/validation/solver"
mkdir -p "$out"
if [[ -e "$out/static" || -e "$out/transient" ]]; then
  echo "Choose a clean worktree for the solver tests." >&2
  exit 1
fi
unset BESLE_CONFIG_FILE BESLE_MAX_STEPS
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 tests/solver/test_compare_vtk.py
python3 tests/solver/test_acceptance.py
python3 tests/solver/test_installed_profile.py

mkdir -p "$out/probe/OOC"
(
  cd "$out/probe"
  "$mpi" -n 2 "$bin/solver-probe$suffix" normal | tee normal.log
  test "$(grep -c 'WARNING: the volume computed' normal.log)" = 1
  OMPI_MCA_rmaps_base_oversubscribe=1 "$mpi" -n 8 "$bin/solver-probe$suffix" wide | tee wide.log
  grep -q 'PASS: large Distr_mat2' wide.log
  grep -q 'PASS: large Join_mat2' wide.log
  grep -q 'PASS: regional mass known solution' normal.log
  grep -q 'PASS: sparse triplets' normal.log
  grep -q 'PASS: 64-bit windows' normal.log
  grep -q 'PASS: optional cohesive' normal.log
  grep -q 'WARNING: the volume computed.*-1.6667E-01' normal.log
  if "$mpi" -n 2 "$bin/solver-probe$suffix" singular > singular.log 2>&1; then
    echo "The singular system returned success" >&2
    exit 1
  fi
  cat singular.log
  grep -Eq 'MUMPS ERROR .*INFOG\(1\)= *-10([^0-9]|$)' singular.log
  grep -q 'Numerically singular matrix' singular.log
  grep -q 'BESLE ABORTED' singular.log
  # This injected status tests error reporting, not an eight-rank solve.
  if OMPI_MCA_rmaps_base_oversubscribe=1 "$mpi" -n 8 "$bin/solver-probe$suffix" allocation > allocation.log 2>&1; then
    echo "The allocation failure returned success" >&2
    exit 1
  fi
  cat allocation.log
  grep -Eq 'MUMPS ERROR .*INFOG\(1\)= *-13([^0-9]|$)' allocation.log
  grep -q 'Memory allocation failed' allocation.log
  grep -q 'BESLE ABORTED' allocation.log
  if grep -q 'COMPLETED!' singular.log allocation.log; then
    echo "The failed solver reported completion" >&2
    exit 1
  fi
)

mkdir -p "$out/static/"{Mesh,Material,OOC,Results}
cp tests/solver/static.nml "$out/static/BESLE.nml"
cp tests/solver/cube.dat "$out/static/Mesh/"
cp BESLE_ROOT/Material/Data/Isotropic/Material_9.dat "$out/static/Material/"
(
  cd "$out/static"
  "$mpi" -n 2 "$bin/BESLE$suffix" | tee BESLE.log
  grep -q 'NOTE: Transient=0 and Quasi_static=0' BESLE.log
  grep -q 'NOTE: Static_steps < 1' BESLE.log
  test "$(grep -c 'STEP :' BESLE.log)" = 1
  python3 "$root/tests/solver/check_static.py" Results/Results.vtk
)

mkdir -p "$out/transient/Results"
(
  mkdir -p "$out/transient/Mesh/Box" "$out/transient/Material/Data/Isotropic"
  cp BESLE_ROOT/BESLE.nml "$out/transient/"
  cp BESLE_ROOT/Mesh/Box/Transient.dat "$out/transient/Mesh/Box/"
  cp BESLE_ROOT/Material/Data/Isotropic/Material_9.dat "$out/transient/Material/Data/Isotropic/"
  cd "$out/transient"
  mkdir -p OOC
  BESLE_MAX_STEPS=1 "$mpi" -n 2 "$bin/BESLE$suffix" | tee "$out/transient/BESLE.log"
  test "$(grep -c 'STEP :' "$out/transient/BESLE.log")" = 1
  python3 "$root/tools/check_english_ui.py" --log "$out/transient/BESLE.log"
  test -s Results/Results_1.vtk
)

source tests/solver/run-config.sh
