# The old binary is still tested with its original flags. Also run the
# unchanged historical sources with the arithmetic of the new candidate.
source tests/solver/profiles.sh
build_profile build-fast
build_profile build-phase2-strict
mkdir -p "$out/baseline-strict"
cp build-phase2-strict/compile_commands.json "$out/baseline-strict/"
sha256sum "$BESLE_BASELINE_BIN" "build-phase2-strict/bin/BESLE$suffix" > "$out/baseline-strict/binaries.sha256"
baseline_cases=(static legacy half)
if [[ -n "${OPENBLAS_CORETYPE:-}" ]]; then baseline_cases+=(auto-blas); fi

run_reference() (
  local base="$out/$1/$name" solver="$2" inputs="$3"
  mkdir -p "$base/"{OOC,Results}
  cp -R "$out/$name/Mesh" "$out/$name/Material" "$base/"
  if [[ "$inputs" == legacy && ( "$name" == half || "$name" == auto-blas ) ]]; then
    sed 's/1[.]0000000000000000d8/5.0000000000000000d7/' "$fixtures/legacy.nml" > "$base/BESLE.nml"
  else
    cp "$out/$name/BESLE.nml" "$base/"
  fi
  # Compare the reader under identical numerical algorithms. The default
  # solver's separate migration checks below use the production algorithms.
  export BESLE_DRM_MASS=inverse BESLE_STRESS_RECOVERY=legacy
  cd "$base"
  if [[ "$name" == auto-blas ]]; then unset OPENBLAS_CORETYPE; fi
  BESLE_MAX_STEPS=1 "$mpi" -n 2 "$solver" > BESLE.log 2>&1 || { tail -80 BESLE.log; exit 1; }
  test "$(grep -c 'STEP :' BESLE.log)" = 1
)

check_reference() {
  echo "Checking pre-extension results on this host: $1 versus $2"
  if [[ "$name" == static ]]; then
    python3 tests/solver/check_constraints.py "$out/$1/Results/Results.vtk" "$out/$2/Results/Results.vtk"
  else
    compare_results "$1" "$2"
  fi
}

for name in "${baseline_cases[@]}"; do
  run_reference baseline "$BESLE_BASELINE_BIN" legacy
  run_reference fast-match "$root/build-fast/bin/BESLE$suffix" current
  run_reference baseline-strict "$root/build-phase2-strict/bin/BESLE$suffix" legacy
  check_reference "baseline/$name" "fast-match/$name"
  if [[ "$name" == static ]]; then
    check_reference "baseline-strict/$name" "$name"
  fi
  run_reference matched-strict "$bin/BESLE$suffix" current
  check_reference "baseline-strict/$name" "matched-strict/$name"
  # Keep the direct migration delta visible, including any failed comparisons.
  # The static case includes an intentional change to clamped coordinates.
  if [[ "$name" != static ]]; then
    report="$out/baseline-strict/$name/migration.json"
    python3 tools/compare_vtk.py "$out/baseline-strict/$name/Results" "$out/$name/Results" \
      --rtol 1e-6 --atol 1e-9 --max-relative-l2 1e-10 --report "$report" || {
        test "$?" = 1 || exit 1
        require_numeric_delta "$report"
        echo "::warning::Previous strict and current defaults differ for $name. See the strict migration record."
      }
    report="$out/baseline/$name/migration.json"
    python3 tools/compare_vtk.py "$out/baseline/$name/Results" "$out/$name/Results" \
      --rtol 1e-6 --atol 1e-9 --max-relative-l2 1e-10 --report "$report" || {
        test "$?" = 1 || exit 1
        require_numeric_delta "$report"
        echo "::warning::Historical binary and new release differ for $name. See baseline/$name/migration.json."
      }
  fi
done
