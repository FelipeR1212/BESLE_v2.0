#!/usr/bin/env bash
# Compare the actual Release binary with checked and diagnostic controls.
set -euo pipefail
mpi=${MPIEXEC:-mpiexec}
unset OPENBLAS_CORETYPE BESLE_CONFIG_FILE
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BESLE_MAX_STEPS=1
repo="$PWD"
suffix=""
if [[ -f build/bin/BESLE.exe ]]; then suffix=.exe; fi
source tests/solver/profiles.sh
check_root="$repo/validation/solver"
out="$check_root/bounds"
mkdir -p "$out/"{Mesh/Box,Material/Data/Isotropic}
cp BESLE_ROOT/Mesh/Box/Transient.dat "$out/Mesh/Box/"
cp BESLE_ROOT/Material/Data/Isotropic/Material_9.dat "$out/Material/Data/Isotropic/"
cp BESLE_ROOT/BESLE.nml "$out/"

# Reuse build/bin/BESLE itself as the strict candidate. Never substitute a
# separately configured binary for the production target in these comparisons.
for trial in strict bounds debug fast; do
  trial_dir="$check_root/$trial"
  mkdir -p "$trial_dir"
  if [[ "$trial" == strict ]]; then
    builddir=build
  else
    builddir=build-$trial
    build_profile "$builddir" > "$trial_dir/build.log" 2>&1 || {
      tail -90 "$trial_dir/build.log"; exit 1; }
  fi
  cp "$builddir/compile_commands.json" "$trial_dir/"
done
python3 tests/solver/check_profiles.py "$check_root"
if cmake -S . -B build-stale -G Ninja -DBESLE_FAST_MATH=ON > "$check_root/fast/cache.log" 2>&1; then
  echo "A legacy fast-math cache was silently accepted" >&2
  exit 1
fi
grep -q 'Obsolete BESLE_FAST_MATH=ON' "$check_root/fast/cache.log"
if cmake --install build-fast --prefix "$check_root/rejected" > "$check_root/fast/install.log" 2>&1; then
  echo "The diagnostic solver must never be installed" >&2
  exit 1
fi
grep -q 'fast-math control cannot be installed' "$check_root/fast/install.log"
test ! -f "$check_root/rejected/BESLE$suffix"

run_transient() (
  local dest="$1" builddir="$2" cap="$3"
  mkdir -p "$dest/"{OOC,Results}
  if [[ "$dest" != "$out" ]]; then cp -R "$out/Mesh" "$out/Material" "$out/BESLE.nml" "$dest/"; fi
  cd "$dest"
  BESLE_MAX_STEPS="$cap" "$mpi" -n 2 "$repo/$builddir/bin/BESLE$suffix" > BESLE.log 2>&1 || {
    tail -70 BESLE.log; exit 1; }
  test "$(grep -c 'STEP :' BESLE.log)" = "$cap"
  grep -q 'TOTAL PROCESSING TIME' BESLE.log
  for ((step=1; step<=cap; step++)); do test -s "Results/Results_$step.vtk"; done
)
compare_strict() {
  python3 tools/compare_vtk.py "$1/Results" "$2/Results" --rtol 1e-6 --atol 1e-9 \
    --max-relative-l2 1e-10 --report "$3"
}

run_transient "$out" build-bounds 1
run_transient "$check_root/strict" build 1
run_transient "$check_root/debug" build-debug 1
for trial in strict debug; do
  compare_strict "$out" "$check_root/$trial" "$check_root/$trial/comparison.json"
done

# Same host, mesh, MPI size and BLAS selection. Only the solver profile varies.
base="$check_root/integration"
for trial in strict debug fast; do
  builddir=build-$trial
  if [[ "$trial" == strict ]]; then builddir=build; fi
  python3 tests/solver/integration_control.py prepare "$base/$trial"
  (
    cd "$base/$trial"
    "$mpi" -n 2 "$repo/$builddir/bin/BESLE$suffix" > BESLE.log 2>&1 || { tail -70 BESLE.log; exit 1; }
    grep -q 'TOTAL PROCESSING TIME' BESLE.log
  )
  python3 tests/solver/integration_control.py measure "$base/$trial"
done
compare_strict "$base/strict" "$base/debug" "$base/strict-vs-debug.json"
compare_strict "$base/strict" "$base/fast" "$base/comparison.json"

# Include the first updates of the transient history, with the original dt.
base="$check_root/history"
run_transient "$base/strict" build 3
run_transient "$base/debug" build-debug 3
compare_strict "$base/strict" "$base/debug" "$base/strict-vs-debug.json"

source tests/solver/check_dispatch.sh

# The legacy Makefile uses the same system MUMPS and OpenBLAS in this test.
# Switch profiles in one directory to catch accidental reuse of stale objects.
if [[ -z "$suffix" ]]; then
  make_dir="$repo/build-make"
  mkdir -p "$make_dir/"{MUMPS/src,bin}
  ln -s "$repo/BESLE_ROOT/src" "$make_dir/src"
  ln -s /usr/include "$make_dir/MUMPS/include"
  cp BESLE_ROOT/Makefile "$make_dir/"
  cp BESLE_ROOT/Make.inc/Makefile.inc.MUMPS_Run "$make_dir/MUMPS/Makefile.inc"
  for profile in Release Debug; do
    target="$check_root/make-$profile"
    mkdir -p "$target"
    make -C "$make_dir" BESLE PROFILE="$profile" FC=mpifort \
      LIBDMUMPS="-ldmumps_ptscotch -lmumps_common_ptscotch" LORDERINGS= \
      LIBS="-lscalapack-openmpi -llapack" LIBBLAS=-lopenblas > "$target/build.log" 2>&1 || {
        tail -60 "$target/build.log"; exit 1; }
    test "$(grep -c '^mpifort .* -c src/' "$target/build.log")" = 22
    cp "$make_dir/BESLE" "$make_dir/bin/"
    sha256sum "$make_dir/bin/BESLE" > "$target/binary.sha256"
    run_transient "$target" build-make 1
    compare_strict "$check_root/strict" "$target" "$target/comparison.json"
  done
fi
