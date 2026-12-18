#!/usr/bin/env bash
# Source after bounds.sh has built the default, fast and Debug solvers.
# The optional forced kernel never changes the production selection.
set -euo pipefail
check_root="$repo/validation/solver"
bench="$check_root/dispatch"
mkdir -p "$bench"
export OPENBLAS_VERBOSE=2
if [[ "$suffix" == ".exe" ]]; then
  powershell.exe -NoProfile -Command 'Get-CimInstance Win32_Processor | Select-Object Name,NumberOfCores,NumberOfLogicalProcessors | ConvertTo-Json; (Get-Item "$env:SystemRoot\System32\msmpi.dll").VersionInfo | Select-Object FileVersion,ProductVersion | ConvertTo-Json' > "$bench/host.txt"
  pacman -Q | grep -Ei 'msmpi|mumps|openblas|scalapack|scotch|gcc-fortran|metis' >> "$bench/host.txt"
else
  LC_ALL=C lscpu | grep -E '^Model name|^CPU\(s\)|^Architecture' > "$bench/host.txt"
  dpkg-query -W | grep -Ei 'openmpi|mumps|openblas|scalapack|scotch|gfortran|metis' >> "$bench/host.txt"
fi
sha256sum build{,-bounds,-debug,-fast}/bin/BESLE"$suffix" > "$bench/binaries.sha256"
ldd "build/bin/BESLE$suffix" > "$bench/dependencies.txt"
function run_selection {
  local title="$1" builddir="$2" core="$3" dir="$bench/$1"
  mkdir -p "$dir/"{OOC,Results}
  cp -R "$out/Mesh" "$out/Material" "$out/BESLE.nml" "$dir/"
  (
    cd "$dir"
    if [[ "$core" = auto ]]; then unset OPENBLAS_CORETYPE; else export OPENBLAS_CORETYPE="$core"; fi
    code=0
    timeout -k 10s 120s "$mpi" -n 2 "$repo/$builddir/bin/BESLE$suffix" > BESLE.log 2>&1 || code=$?
    echo "$code" > exit-code.txt
    grep -i 'Core:' BESLE.log | head -n 4 || true
    if [[ "$code" != 0 ]] || ! grep -q 'TOTAL PROCESSING TIME' BESLE.log || ! test -s Results/Results_1.vtk; then
      tail -35 BESLE.log
      echo "::warning::Incomplete CPU diagnostic $title, exit $code"
      return 1
    fi
    if [[ "$core" != auto ]] && ! grep -Fiq "Core: $core" BESLE.log; then
      echo "::warning::CPU diagnostic $title did not confirm the requested kernel."
      return 1
    fi
  )
}
function compare_selection {
  local label="$1" reference="$2" candidate="$3" code=0
  python3 tools/compare_vtk.py "$reference/Results" "$candidate/Results" --rtol 1e-6 --atol 1e-9 \
    --max-relative-l2 1e-10 --report "$bench/$label.json" || code=$?
  test -s "$bench/$label.json"
  if [[ "$code" = 1 && "${4:-required}" == diagnostic ]]; then
    require_numeric_delta "$bench/$label.json"
    echo "::warning::VTK limits exceeded for $label. See dispatch/$label.json."
  elif [[ "$code" != 0 ]]; then
    return "$code"
  fi
}
run_selection fast-auto build-fast auto
run_selection fast-fixed build-fast Sandybridge
run_selection strict-fixed build Sandybridge
compare_selection bounds-only "$check_root/strict" "$out"
compare_selection fast-math-auto "$check_root/strict" "$bench/fast-auto" diagnostic
compare_selection fast-math-fixed "$bench/strict-fixed" "$bench/fast-fixed" diagnostic
compare_selection strict-vs-debug "$check_root/strict" "$check_root/debug"
compare_selection dispatch-fast "$bench/fast-fixed" "$bench/fast-auto" diagnostic
compare_selection dispatch-strict "$bench/strict-fixed" "$check_root/strict"
# Gate this isolated cross-check on the instruction sets the kernel needs.
gcc -x c -o "$bench/cpu-check$suffix" - <<'EOF'
int main(void) {
#if defined(__x86_64__) || defined(__i386__)
  return !(__builtin_cpu_supports("avx2") && __builtin_cpu_supports("fma"));
#else
  return 1;
#endif
}
EOF
if "$bench/cpu-check$suffix"; then
  if run_selection haswell build Haswell; then
    compare_selection forced-haswell "$bench/strict-fixed" "$bench/haswell" diagnostic
  fi
else
  echo "Skipped. CPU lacks AVX2 or FMA." > "$bench/haswell-skipped.txt"
fi
rm -f "$bench/cpu-check$suffix"
