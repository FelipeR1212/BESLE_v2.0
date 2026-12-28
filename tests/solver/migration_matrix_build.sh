#!/usr/bin/env bash
set -euo pipefail
test "$GITHUB_ACTIONS" = true
test "$(git -C reference-phase2 rev-parse HEAD)" = 3342582616c78ac9d42b4309bcf4118552a743bf
out=validation/lab
mkdir -p "$out" stage
src=BESLE_ROOT/src/Response_S_S.f90
cp CMakeLists.txt stage/current.cmake
cp "$src" stage/current.f90
cp "reference-phase2/$src" stage/old.f90
cp reference-phase2/CMakeLists.txt stage/original.cmake
restore_sources() {
  cp stage/current.f90 "$src"
  cp stage/old.f90 "reference-phase2/$src"
  cp stage/original.cmake reference-phase2/CMakeLists.txt
}
trap restore_sources EXIT
python3 tests/solver/migration_matrix_trial.py prepare
hook="$PWD/tests/solver/strict-reference.cmake"
suffix=
if [[ ${MSYSTEM:-} == UCRT64 ]]; then
  suffix=.exe
  flags=(-DCMAKE_Fortran_COMPILER=/ucrt64/bin/mpifort.exe -DCMAKE_PREFIX_PATH=/ucrt64)
  hook=$(cygpath -m "$hook")
  echo "LAB_UCRT=$(cygpath -w /ucrt64/bin)" >> "$GITHUB_ENV"
  pacman -Q | grep '^mingw-w64-ucrt-x86_64-' > "$out/packages.txt"
else
  lib=/usr/lib/x86_64-linux-gnu
  flags=(-DCMAKE_Fortran_COMPILER=mpifort -DMUMPS_DMUMPS_LIBRARY="$lib/libdmumps_ptscotch.so"
         -DMUMPS_COMMON_LIBRARY="$lib/libmumps_common_ptscotch.so")
  dpkg-query -W | grep -Ei 'openmpi|mumps|openblas|lapack|gfortran|metis' > "$out/packages.txt"
fi
for base in fast strict current; do
  root=reference-phase2
  build=build-$base
  options=()
  if [[ $base == current ]]; then root=.; build=build; fi
  if [[ $base == strict ]]; then options+=("-DCMAKE_PROJECT_BESLE_INCLUDE=$hook"); fi
  restore_sources
  for mode in stock probe; do
    name=$base-$mode
    if [[ $mode == probe ]]; then
      cp stage/trial.f90 "$root/$src"
      if [[ $base == fast ]]; then
        printf '\nset_property(SOURCE %s APPEND PROPERTY COMPILE_OPTIONS -fno-fast-math -ffp-contract=off)\n' "$src" >> "$root/CMakeLists.txt"
      fi
    fi
    cmake -S "$root" -B "$build" -G Ninja -DCMAKE_BUILD_TYPE=Release \
      -DCMAKE_EXPORT_COMPILE_COMMANDS=ON -DBESLE_BUILD_AUXILIARIES=OFF "${flags[@]}" "${options[@]}"
    cmake --build "$build" --parallel 2 --target BESLE
    cp "$build/bin/BESLE$suffix" "stage/$name$suffix"
    sha256sum "stage/$name$suffix" >> "$out/binaries.sha256"
    cp "$build/compile_commands.json" "$out/$name.json"
    cp "$root/CMakeLists.txt" "$out/$name.cmake"
    (cd "$root/BESLE_ROOT/src"; sha256sum *.f90) > "$out/$name.sources"
    (cd "$build/CMakeFiles/BESLE.dir/BESLE_ROOT/src"; sha256sum *.f90.o*) > "$out/$name.objects"
  done
done
cp "stage/current-stock$suffix" "build/bin/BESLE$suffix"
restore_sources
# Git for Windows can check out CRLF while MSYS2 git expects LF.
# Compare to the original checkout byte for byte, then verify against Git.
python3 - <<'CHECK'
from pathlib import Path
for folder, prior, cmake in (('.', 'current.f90', 'current.cmake'),
                             ('reference-phase2', 'old.f90', 'original.cmake')):
    for original, working in ((prior, 'BESLE_ROOT/src/Response_S_S.f90'), (cmake, 'CMakeLists.txt')):
        path = Path(folder)/working
        if path.read_bytes() != (Path('stage')/original).read_bytes():
            raise ValueError('Checkout restoration failed for ' + str(path))
        print('Restored original bytes for', path)
CHECK
git diff --ignore-cr-at-eol --exit-code -- "$src" CMakeLists.txt
git -C reference-phase2 diff --ignore-cr-at-eol --exit-code -- "$src" CMakeLists.txt
