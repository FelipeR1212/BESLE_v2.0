# Sourced from the repository root by run-config.sh and bounds.sh.
# Use the same compiler and libraries as the default CMake build.
build_profile() {
  local dir="$1" src=. config=Release
  local -a flags
  if [[ -f build/bin/BESLE.exe ]]; then
    flags=(-DCMAKE_Fortran_COMPILER=/ucrt64/bin/mpifort.exe -DCMAKE_PREFIX_PATH=/ucrt64)
  else
    local lib=/usr/lib/x86_64-linux-gnu
    flags=(-DCMAKE_Fortran_COMPILER=mpifort -DMUMPS_DMUMPS_LIBRARY="$lib/libdmumps_ptscotch.so"
           -DMUMPS_COMMON_LIBRARY="$lib/libmumps_common_ptscotch.so")
  fi
  case "$dir" in
    build-fast) flags+=(-DBESLE_DIAGNOSTIC_FAST_MATH=ON) ;;
    build-debug) config=Debug ;;
    build-bounds) flags+=("-DCMAKE_Fortran_FLAGS=-g -fcheck=bounds -fbacktrace") ;;
    build-phase2-strict)
      src=reference-phase2
      local hook="$PWD/tests/solver/strict-reference.cmake"
      if [[ -f build/bin/BESLE.exe ]]; then hook=$(cygpath -m "$hook"); fi
      flags+=("-DCMAKE_PROJECT_BESLE_INCLUDE=$hook")
      ;;
    *) echo "Unknown solver profile $dir" >&2; return 1 ;;
  esac
  cmake -S "$src" -B "$dir" -G Ninja -DCMAKE_BUILD_TYPE="$config" -DBESLE_BUILD_AUXILIARIES=OFF \
    -DCMAKE_EXPORT_COMPILE_COMMANDS=ON "${flags[@]}" || return 1
  cmake --build "$dir" --parallel 2 --target BESLE
}

# Only numerical differences in explicit diagnostic comparisons are advisory.
require_numeric_delta() {
  python3 - "$1" <<'PY'
import json, sys
from pathlib import Path
r = json.loads(Path(sys.argv[1]).read_text())
if (r["structural_errors"] or not r["tokens"] or r["status"] != "failed"
        or not (r["violations"] or r["relative_l2_limit_exceeded"])):
    raise SystemExit("Invalid diagnostic comparison " + sys.argv[1])
PY
}
