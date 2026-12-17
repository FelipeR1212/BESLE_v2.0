# Sourced by run.sh after the default transient test, from the repository root.
fixtures="$root/tests/solver/config"
compare_results() {
  python3 "$root/tools/compare_vtk.py" "$out/$1/Results" "$out/$2/Results" \
    --rtol 1e-6 --atol 1e-9 --max-relative-l2 1e-10
}

# Repeat the quick run with the unmodified 18-key Windows configuration.
mkdir -p "$out/legacy/"{OOC,Results}
cp -R "$out/transient/Mesh" "$out/transient/Material" "$out/legacy/"
cp "$fixtures/legacy.nml" "$out/legacy/BESLE.nml"
(
  cd "$out/legacy"
  BESLE_MAX_STEPS=1 "$mpi" -n 2 "$bin/BESLE$suffix" > BESLE.log
  test "$(grep -c 'STEP :' BESLE.log)" = 1
)
compare_results legacy transient

# Edit the load only, then rerun the same solver without recompilation.
mkdir -p "$out/half/"{OOC,Results}
cp -R "$out/transient/Mesh" "$out/transient/Material" "$out/half/"
sed 's/1[.]0000000000000000d8/5.0000000000000000d7/' BESLE_ROOT/BESLE.nml > "$out/half/BESLE.nml"
(
  cd "$out/half"
  BESLE_MAX_STEPS=1 "$mpi" -n 2 "$bin/BESLE$suffix" > BESLE.log 2>&1
  test "$(grep -c 'STEP :' BESLE.log)" = 1
)

# Keep an independent CPU-dispatch diagnostic alongside the controlled BLAS
# comparison. Use the same inputs, binary and host. Record the kernel in logs.
if [[ -n "${OPENBLAS_CORETYPE:-}" ]]; then
  echo "OpenBLAS workflow kernel: $OPENBLAS_CORETYPE"
  mkdir -p "$out/auto-blas/"{OOC,Results}
  cp -R "$out/half/Mesh" "$out/half/Material" "$out/half/BESLE.nml" "$out/auto-blas/"
  (
    cd "$out/auto-blas"
    unset OPENBLAS_CORETYPE
    BESLE_MAX_STEPS=1 "$mpi" -n 2 "$bin/BESLE$suffix" > BESLE.log 2>&1
    test "$(grep -c 'STEP :' BESLE.log)" = 1
    test -s Results/Results_1.vtk
  )
fi

# Isolate reader regressions from machine-dependent BLAS variation. Run the
# pre-extension binary under the same compiler, MPI, BLAS and host as this build.
if [[ -n "${BESLE_BASELINE_BIN:-}" ]]; then
  baseline_cases=(static legacy half)
  if [[ -n "${OPENBLAS_CORETYPE:-}" ]]; then baseline_cases+=(auto-blas); fi
  for name in "${baseline_cases[@]}"; do
    (
      base="$out/baseline/$name"
      mkdir -p "$base/"{OOC,Results}
      cp -R "$out/$name/Mesh" "$out/$name/Material" "$base/"
      case "$name" in
        half|auto-blas)
          sed 's/1[.]0000000000000000d8/5.0000000000000000d7/' "$fixtures/legacy.nml" > "$base/BESLE.nml"
          ;;
        *) cp "$out/$name/BESLE.nml" "$base/" ;;
      esac
      cd "$base"
      if [[ "$name" == auto-blas ]]; then unset OPENBLAS_CORETYPE; fi
      BESLE_MAX_STEPS=1 "$mpi" -n 2 "$BESLE_BASELINE_BIN" > BESLE.log 2>&1 || { tail -80 BESLE.log; exit 1; }
      test "$(grep -c 'STEP :' BESLE.log)" = 1
    )
    echo "Checking pre-extension results on this host: $name"
    if [[ "$name" == static ]]; then
      python3 tests/solver/check_constraints.py "$out/baseline/static/Results/Results.vtk" "$out/static/Results/Results.vtk"
    else
      compare_results "baseline/$name" "$name"
    fi
  done
fi

for name in P1A P1B P2A P2B; do
  dir="$out/$name"
  mkdir -p "$dir/"{Mesh/Custom,Material/Data/Isotropic,OOC,Results}
  cp "$fixtures/$name.nml" "$dir/BESLE.nml"
  cp "$fixtures/Model.dat" "$dir/Mesh/Custom/"
  cp "$fixtures/Iso_nu03.dat" "$dir/Material/Data/Isotropic/"
done

mkdir -p "$out/shear/"{Mesh,Material,OOC,Results}
cp "$fixtures/shear.nml" "$out/shear/BESLE.nml"
cp tests/solver/cube.dat "$out/shear/Mesh/"
cp BESLE_ROOT/Material/Data/Isotropic/Material_7.dat "$out/shear/Material/"
(cd "$out/shear" && "$mpi" -n 2 "$bin/solver-probe$suffix" faces | tee faces.log)
python3 tests/solver/group_cases.py "$out"

for name in P1A P1B P2A P2B shear groups1 groups2; do
  (
    cd "$out/$name"
    echo "Running $name"
    "$mpi" -n 2 "$bin/BESLE$suffix" > BESLE.log 2>&1 || { tail -80 BESLE.log; exit 1; }
    if [[ "$name" == groups* ]]; then
      grep -q 'Element groups override' BESLE.log
      test "$(grep -c 'STEP :' BESLE.log)" = 2
    else
      test "$(grep -c 'STEP :' BESLE.log)" = 1
    fi
  )
done
grep -q 'NOTE: Transient=0 and Quasi_static=0' "$out/P2B/BESLE.log"
grep -q 'Test/Mat_1.dat' "$out/groups2/BESLE.log"
compare_results P2A P2B

# Reproduce the old near-zero-density method independently. CI rebuilds rc1.
mkdir -p "$out/P2control/"{Results,OOC}
cp -R "$out/P2B/Mesh" "$out/P2B/Material" "$out/P2control/"
sed 's/transient = 0/transient = 1, time_steps = 1, dt = 1.d-6, density = 1.d-12/' \
  "$fixtures/P2B.nml" > "$out/P2control/BESLE.nml"
(
  cd "$out/P2control"
  if [[ -z "${BESLE_REFERENCE_BIN:-}" ]]; then
    echo "Local run: using the current binary for the transient control."
  fi
  "$mpi" -n 2 "${BESLE_REFERENCE_BIN:-$bin/BESLE$suffix}" > BESLE.log 2>&1 || { tail -80 BESLE.log; exit 1; }
  test "$(grep -c 'STEP :' BESLE.log)" = 1
)

# Fail before assembly with a specific diagnostic and a nonzero MPI status.
reject_config() {
  local dir="$out/invalid/$1"
  mkdir -p "$dir"
  printf '&BESLE_CONFIG\n    %s\n/\n' "$2" > "$dir/BESLE.nml"
  (
    cd "$dir"
    if "$mpi" -n 2 "$bin/BESLE$suffix" > BESLE.log 2>&1; then
      echo "Unexpected success for $1" >&2
      exit 1
    fi
    grep -F "BESLE CONFIGURATION ERROR: $3" BESLE.log
  )
}
reject_config modes 'transient=1, quasi_static=1' 'transient and quasi_static cannot both be 1'
reject_config face 'box_face_3=0,1,0,2,0,0' 'box_face_3 needs'
reject_config groups 'bc_groups=2' 'fileplace_BCs is required'
reject_config materials 'n_materials=2' 'material_coefficients_database is required'
reject_config integration 'int_type=3' 'int_type must be'

# Use the unmodified General inputs. Stop at the boundary-condition stage of
# the 57-region model. The two smaller group cases above include actual solves.
mkdir -p "$out/P3/Results" "$out/P3/Mesh/General/"{Meshes/DAT,BCs/BCs_DAT} "$out/P3/Material/Data/Others/Composite"
cp "$fixtures/P3.nml" "$out/P3/BESLE.nml"
cp BESLE_ROOT/Material/Data/Others/Composite/*.dat "$out/P3/Material/Data/Others/Composite/"
cp BESLE_ROOT/Mesh/General/General.nml "$out/P3/Mesh/General/"
cp -R BESLE_ROOT/Mesh/General/Meshes/Obj "$out/P3/Mesh/General/Meshes/"
cp -R BESLE_ROOT/Mesh/General/BCs/BCs_Obj "$out/P3/Mesh/General/BCs/"
(
  cd "$out/P3/Mesh/General"
  "$bin/BESLE-General$suffix" | tee General.log
  cd ../..
  export OMPI_MCA_rmaps_base_oversubscribe=1
  "$mpi" -n 8 "$bin/solver-probe$suffix" p3 | tee inputs.log
  grep -q 'PASS: P3 inputs' inputs.log
)

python3 tests/solver/check_cases.py "$out"
python3 tests/solver/check_constraints.py "$out"
python3 tests/solver/check_inputs.py "$out" "$mpi" "$bin/BESLE$suffix"
if [[ "$suffix" == .exe ]]; then
  python3 tests/solver/check_launcher.py "$out"
fi
