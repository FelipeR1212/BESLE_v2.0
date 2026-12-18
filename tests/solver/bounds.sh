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

# Diagnostic builds use identical inputs, BLAS dispatch and MPI sizes on this
# machine. Keep differences visible without changing the release tolerances.
cd - > /dev/null
repo="$PWD"
suffix=""
if [[ -f build/bin/BESLE.exe ]]; then suffix=.exe; fi
for trial in strict debug; do
  trial_dir="$repo/validation/solver/$trial"
  mkdir -p "$trial_dir/"{OOC,Results}
  cp -R "$out/Mesh" "$out/Material" "$out/BESLE.nml" "$trial_dir/"
  config=Release
  if [[ "$trial" == debug ]]; then config=Debug; fi
  cmake -S . -B "build-$trial" -G Ninja -DCMAKE_BUILD_TYPE="$config" -DBESLE_BUILD_AUXILIARIES=OFF \
    -DBESLE_FAST_MATH=OFF -DCMAKE_EXPORT_COMPILE_COMMANDS=ON "${flags[@]}"
  cmake --build "build-$trial" --parallel 2 --target BESLE > "$trial_dir/build.log" 2>&1 || {
    tail -90 "$trial_dir/build.log"; exit 1; }
  cp "build-$trial/compile_commands.json" "$trial_dir/"
  (
    cd "$trial_dir"
    "$mpi" -n 2 "$repo/build-$trial/bin/BESLE$suffix" > BESLE.log 2>&1 || { tail -70 BESLE.log; exit 1; }
    test "$(grep -c 'STEP :' BESLE.log)" = 1
    test -s Results/Results_1.vtk
  )
  python3 tools/compare_vtk.py "$out/Results" "$trial_dir/Results" --rtol 1e-6 --atol 1e-9 \
    --max-relative-l2 1e-10 > "$trial_dir/comparison.json" || {
    echo "::warning::First-step VTK differs for $trial. Inspect comparison.json before accepting numerical equivalence."
  }
  cat "$trial_dir/comparison.json"
done

# Repeat a geometrically sensitive static test with the two Release binaries
# on one host. Only the fast-math switch changes between these two builds.
base="$repo/validation/solver/integration"
for trial in fast strict; do
  builddir=build
  if [[ "$trial" == strict ]]; then builddir=build-strict; fi
  python3 tests/solver/integration_control.py prepare "$base/$trial"
  (
    cd "$base/$trial"
    "$mpi" -n 2 "$repo/$builddir/bin/BESLE$suffix" > BESLE.log 2>&1 || { tail -70 BESLE.log; exit 1; }
    grep -q 'TOTAL PROCESSING TIME' BESLE.log
  )
  python3 tests/solver/integration_control.py measure "$base/$trial"
done
python3 tools/compare_vtk.py "$base/strict/Results" "$base/fast/Results" --rtol 1e-6 --atol 1e-9 \
  --max-relative-l2 1e-10 --report "$base/comparison.json" || {
    test -s "$base/comparison.json"
    echo "::warning::Near-face integration VTK exceeds tolerances. Inspect integration/comparison.json."
  }

# Isolate bounds checks, optimizer flags and BLAS dispatch on this host.
source tests/solver/check_dispatch.sh
