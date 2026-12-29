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
  export BESLE_DRM_MASS="${4:-inverse}" BESLE_STRESS_RECOVERY="${5:-legacy}"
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

# Reuse the current stock executable, not a recompiled or instrumented module.
# The two intermediate paths are observations. The authoritative comparison
# remains baseline-strict versus the original run produced by run-config.sh.
migration_factor_pair() {
  local left="$1" right="$2" role="$3"
  local report="$out/migration-stock/$name/$role.json"
  python3 tools/compare_vtk.py "$out/$left/Results" "$out/$right/Results" \
    --rtol 1e-6 --atol 1e-9 --max-relative-l2 1e-10 --report "$report" || {
      test "$?" = 1 || exit 1
      require_numeric_delta "$report"
    }
}

migration_factor_runs() (
  local stock="$bin/BESLE$suffix" dir="$out/migration-stock/$name"
  local first="migration-stock/balanced-inverse/$name" second="migration-stock/legacy-ordered/$name"
  mkdir -p "$dir"
  sha256sum -c "$out/migration-stock/before.sha256"
  run_reference migration-stock/balanced-inverse "$stock" current inverse balanced
  run_reference migration-stock/legacy-ordered "$stock" current ordered legacy
  sha256sum -c "$out/migration-stock/before.sha256"
  sha256sum "$stock" > "$dir/current.sha256"
  grep -q 'Stress recovery: balanced DGESV' "$out/$first/BESLE.log"
  test "$(grep -c 'DRM mass ' "$out/$first/BESLE.log" || true)" = 0
  grep -q 'Stress recovery: legacy inverse' "$out/$second/BESLE.log"
  test "$(grep -c 'DRM mass ordered solve, n=432 region=' "$out/$second/BESLE.log")" = 10
  migration_factor_pair "matched-strict/$name" "$first" recovery-inverse
  migration_factor_pair "$second" "$name" recovery-ordered
  migration_factor_pair "matched-strict/$name" "$second" mass-legacy
  migration_factor_pair "$first" "$name" mass-balanced
)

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
    migration_factor_runs
  fi
done
