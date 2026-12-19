#!/usr/bin/env bash
# Full, unmodified General example. Run from a clean repository root.
set -euo pipefail
ranks=${1:-8}
case "$ranks" in
  2|4|8) ;;
  *) echo 'Expected 2, 4 or 8 MPI processes.' >&2; exit 2 ;;
esac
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
sed "s/mpi_processes = 8/mpi_processes = $ranks/" tests/solver/config/P3.nml > "$out/BESLE.nml"
cp BESLE_ROOT/Material/Data/Others/Composite/*.dat "$out/Material/Data/Others/Composite/"
cp BESLE_ROOT/Mesh/General/General.nml "$out/Mesh/General/"
cp -R BESLE_ROOT/Mesh/General/Meshes/Obj "$out/Mesh/General/Meshes/"
cp -R BESLE_ROOT/Mesh/General/BCs/BCs_Obj "$out/Mesh/General/BCs/"
(
  cd "$out/Mesh/General"
  "$bin/BESLE-General$suffix" | tee General.log
  cd ../..
  sha256sum "$bin/BESLE$suffix" "$bin/BESLE-General$suffix" > binaries.sha256
  "$mpi" -n "$ranks" "$bin/solver-probe$suffix" p3 | tee inputs.log
  grep -q 'PASS: P3 inputs' inputs.log
  export BESLE_STATIC_SOLVER=${BESLE_STATIC_SOLVER:-frontal}
  export BESLE_FRONT_THREADS=${BESLE_FRONT_THREADS:-3}
  if [[ "$BESLE_STATIC_SOLVER" == frontal ]]; then export BESLE_FRONT_AUDIT=${BESLE_FRONT_AUDIT:-1}; fi
  {
    printf 'commit=%s\nsolver=%s\nfront_threads=%s\n' "${GITHUB_SHA:-local}" "$BESLE_STATIC_SOLVER" "$BESLE_FRONT_THREADS"
    printf 'OMP_NUM_THREADS=%s\nOPENBLAS_NUM_THREADS=%s\nMKL_NUM_THREADS=%s\n' \
      "$OMP_NUM_THREADS" "$OPENBLAS_NUM_THREADS" "$MKL_NUM_THREADS"
    printf 'OPENBLAS_CORETYPE=%s\nMPI processes=%s\n' "${OPENBLAS_CORETYPE:-automatic}" "$ranks"
    sha256sum "$(command -v "$mpi")"
    if [[ -n "$suffix" ]]; then
      powershell.exe -NoProfile -Command 'Get-CimInstance Win32_Processor | Select-Object Name,NumberOfCores,NumberOfLogicalProcessors | ConvertTo-Json; (Get-Item "$env:SystemRoot\System32\msmpi.dll").VersionInfo | Select-Object FileVersion,ProductVersion | ConvertTo-Json'
      pacman -Q | grep -Ei 'msmpi|mumps|openblas|scalapack|scotch|gcc-fortran|metis'
      sha256sum /c/Windows/System32/msmpi.dll
    else
      LC_ALL=C lscpu | grep -E '^Model name|^CPU\(s\)|^Architecture'
      dpkg-query -W | grep -Ei 'openmpi|mumps|openblas|scalapack|scotch|gfortran|metis'
    fi
    ldd "$bin/BESLE$suffix"
  } > environment.txt
  BESLE_TRACE_ASSEMBLY=1 "$mpi" -n "$ranks" "$bin/BESLE$suffix" 2>&1 | tee BESLE.log
)
if [[ -e "$out/OOC/original.bin" ]]; then
  python3 tests/solver/audit_front.py "$out" 57 77760
fi
python3 tests/solver/check_p3.py "$out" "$ranks"
