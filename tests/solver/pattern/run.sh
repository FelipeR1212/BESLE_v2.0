#!/usr/bin/env bash
# Optional paired diagnostic in an isolated Windows runner. Nothing is staged.
set -euo pipefail
unset BESLE_CONFIG_FILE BESLE_MAX_STEPS
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 GOTO_NUM_THREADS=1
export BESLE_STATIC_SOLVER=frontal BESLE_FRONT_THREADS=3 BESLE_TRACE_ASSEMBLY=1 BESLE_FRONT_AUDIT=1
export GFORTRAN_UNBUFFERED_ALL=y OPENBLAS_VERBOSE=2 OPENBLAS_CORETYPE=Sandybridge
root="$PWD"
dest="$root/validation/pattern"
mpi="/c/Program Files/Microsoft MPI/Bin/mpiexec.exe"
mkdir -p "$dest"
{
  git rev-parse HEAD
  powershell.exe -NoProfile -Command 'Get-CimInstance Win32_Processor | Select-Object Name,NumberOfCores,NumberOfLogicalProcessors | ConvertTo-Json'
  pacman -Q | grep -Ei 'msmpi|mumps|openblas|scalapack|gcc-fortran'
  sha256sum "$mpi" /c/Windows/System32/msmpi.dll
  df -h .
} > "$dest/host.txt"
for mode in fast strict; do
  src="pair-$mode"
  mkdir "$src"
  git archive HEAD | tar -x -C "$src"
  python3 tests/solver/pattern/prepare.py "$src"
  fast=OFF
  if [[ "$mode" = fast ]]; then fast=ON; fi
  cmake -S "$src" -B "build-$mode" -G Ninja -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_Fortran_COMPILER=/ucrt64/bin/mpifort.exe -DCMAKE_PREFIX_PATH=/ucrt64 \
    -DBESLE_BUILD_AUXILIARIES=OFF -DBESLE_BUILD_SOLVER_TESTS=ON \
    -DBESLE_DIAGNOSTIC_FAST_MATH="$fast" -DCMAKE_EXPORT_COMPILE_COMMANDS=ON
  cmake --build "build-$mode" --parallel 2 --target BESLE BESLE-General
  mkdir "$dest/$mode"
  cp "build-$mode/compile_commands.json" "$src/BESLE_ROOT/src/Static_front.inc" "$dest/$mode"
  sha256sum "build-$mode/bin/BESLE.exe" > "$dest/$mode/binary.sha256"
done
python3 - <<'PY'
import sys
from pathlib import Path
sys.path.insert(0,'tests/solver')
from check_profiles import check
for profile in ('fast','strict'):
    check(Path('validation/pattern')/profile,profile,22)
PY
for mode in fast strict; do
  dir="$dest/$mode"
  mkdir -p "$dir/"{Results,OOC}
  if [[ "$mode" = fast ]]; then
    mkdir -p "$dir/"{Mesh/General/Meshes/DAT,Mesh/General/BCs/BCs_DAT,Material/Data/Others/Composite}
    cp tests/solver/config/P3.nml "$dir/BESLE.nml"
    cp BESLE_ROOT/Material/Data/Others/Composite/*.dat "$dir/Material/Data/Others/Composite/"
    cp BESLE_ROOT/Mesh/General/General.nml "$dir/Mesh/General/"
    cp -R BESLE_ROOT/Mesh/General/Meshes/Obj "$dir/Mesh/General/Meshes/"
    cp -R BESLE_ROOT/Mesh/General/BCs/BCs_Obj "$dir/Mesh/General/BCs/"
    (cd "$dir/Mesh/General" && "$root/build-strict/bin/BESLE-General.exe" > General.log)
  else
    cp -R "$dest/fast/"{BESLE.nml,Mesh,Material} "$dir/"
  fi
  (
    cd "$dir"
    find Mesh Material BESLE.nml -type f -print0 | sort -z | xargs -0 sha256sum > input.sha256
    "$mpi" -n 8 "$root/build-$mode/bin/BESLE.exe" > BESLE.log 2>&1 || { tail -25 BESLE.log; exit 1; }
    grep -E 'A_END |PATTERN_|FRONT verified right-hand' BESLE.log
  )
  python3 tests/solver/audit_front.py "$dir" 57 77760
  if [[ "$mode" = fast ]]; then grep -q 'PATTERN_ASSEMBLY_ONLY' "$dir/BESLE.log"; fi
done
python3 tests/solver/pattern/record.py "$dest" --inputs-only
python3 tests/solver/check_p3.py "$dest/strict"
python3 tests/solver/pattern/record.py "$dest"
