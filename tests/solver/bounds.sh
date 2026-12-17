#!/usr/bin/env bash
# A separate executable with array bounds checking, using the host's BLAS choice.
set -euo pipefail
mpi=${MPIEXEC:-mpiexec}
unset OPENBLAS_CORETYPE BESLE_CONFIG_FILE
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BESLE_MAX_STEPS=1
bin="$PWD/build-bounds/bin/BESLE"
if [[ -f build/bin/BESLE.exe ]]; then
  flags=(-DCMAKE_Fortran_COMPILER=/ucrt64/bin/mpifort.exe -DCMAKE_PREFIX_PATH=/ucrt64)
  bin="$bin.exe"
else
  lib=/usr/lib/x86_64-linux-gnu
  flags=(-DCMAKE_Fortran_COMPILER=mpifort -DMUMPS_DMUMPS_LIBRARY="$lib/libdmumps_ptscotch.so"
         -DMUMPS_COMMON_LIBRARY="$lib/libmumps_common_ptscotch.so")
fi
cmake -S . -B build-bounds -G Ninja -DCMAKE_BUILD_TYPE=Release -DBESLE_BUILD_AUXILIARIES=OFF \
  -DCMAKE_Fortran_FLAGS="-g -fcheck=bounds -fbacktrace" "${flags[@]}"
cmake --build build-bounds --parallel 2 --target BESLE
out="$PWD/validation/solver/bounds"
mkdir -p "$out/"{OOC,Results,Mesh/Box,Material/Data/Isotropic}
cp BESLE_ROOT/Mesh/Box/Transient.dat "$out/Mesh/Box/"
cp BESLE_ROOT/Material/Data/Isotropic/Material_9.dat "$out/Material/Data/Isotropic/"
cp BESLE_ROOT/BESLE.nml "$out/"
cd "$out"
"$mpi" -n 2 "$bin" > BESLE.log 2>&1 || { tail -70 BESLE.log; exit 1; }
test "$(grep -c 'STEP :' BESLE.log)" = 1
test -s Results/Results_1.vtk
echo "PASS: bounds-checked first transient step using automatic OpenBLAS"
