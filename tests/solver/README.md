# Solver checks

Use a clean checkout with the same MPI, BLAS, LAPACK and parallel MUMPS
dependencies as BESLE. Configure with `-DBESLE_BUILD_SOLVER_TESTS=ON` and
build into `build/` with a single-configuration generator. From the root run
`bash tests/solver/run.sh`. For MSYS2 set `MPIEXEC` to the full path to
Microsoft MPI's mpiexec.exe. The workflow in
[solver-checks.yml](../../.github/workflows/solver-checks.yml) shows both builds.
The optional probe is separate from the installed program. Evidence goes to
`validation/solver/` in the checkout.

## Two-rank checks

- A triangular face under simple shear tests the actual stress recovery
  and strain routines. For E = 210 GPa, Poisson ratio 0.3 and engineering
  shear 0.001, the expected shear stress is 80.76923 MPa and tensor shear
  strain is 0.0005. This is a local constitutive test.
- A tetrahedron tests free traction on an oblique face and the explicit
  constraint on the base. Reversing all four normals must cause exactly
  one warning for signed volume -1/6 across both orientations.
- Uneven column counts test MPI distribution. A singular two-row system
  must cause MUMPS error -10, a nonzero exit and no completion message.
- The full solver reads the unit cube from René Quispe Rodriguez's Linux
  2.0.1 verification package (`pruebas/mallas/cube.dat`). Here Material_9
  has zero Poisson ratio, so a fixed x=0 face permits the exact solution
  u_x(1) = 0.0005 m under 100 MPa. The mean loaded-face displacement and
  mean axial stress must each agree within 1%. This case exercises the
  static fallback without specifying quasi_static or static_steps.
- The original transient example runs for one step. The workflow compares
  the complete static and transient VTK numeric outputs across platforms
  with relative tolerance 1e-6, absolute tolerance 1e-9 and relative L2
  limit 1e-10. Nonfinite data must fail even if present on both sides.

The separate eight-rank `wide` probe sends a 16,416 by 16,416 double
matrix through the production `Distr_mat2` routine. Every received value
is checked. This total exceeds 2 GiB and uses multiple smaller messages.

## Linux reference suite and installed regression

Run `python3 tests/solver/regression.py` in the Linux CI build. On Windows
the installer job sets `BESLE_TEST_INSTALL_DIR` and runs the script with
`--installed` using a project created by the installed launcher. It checks
2, 4 and 8 ranks. See `packaging-tests/reference/summary.json` for physical
quantities and exceptions. The original nine cases in `reference/` are
namelist translations of the 2.0.1 tests supplied by Rene Quispe Rodriguez.
They explicitly select the Linux defaults (static and Heaviside where
appropriate). The transient inputs preserve the original rounded constants.
MUMPS workspace sizing uses the application default. Cavity and inverted
mesh files preserve all numerical values with whitespace and trailing
decimal zeros removed.

The original shear case leaves translation in Z free. New runs use the
automatic mean-Z datum and verify its diagnostics as well as the original
mean displacement, shear stress and strain limits. Its absolute Z position
depends on that convention. The separate `static_shear_supported` changes
only the Z-min normal restraint and must not invoke the datum. The cavity reference of 1.82 refers to the coarse
mesh. The continuum stress concentration factor is about 2.045.

The eight-rank transient bar has 10 connected regions, 1,920 triangles
and 17,280 degrees of freedom. The separate `groups_50` check applies the
50 original load pairs to a smaller two-region model. It checks every
increment, one LU factorization, 49 additional solves and linearity.

## Configuration checks for the Windows 2.1.1 development branch

The inputs in [config](config) include the Windows examples by René Quispe
Rodriguez, with shorter case names and normalized line endings. P1 and P2
share the same Model.dat and Iso_nu03.dat. The script sets up each case in
its own directory. The tests use the solver binaries directly. Installer
and launcher acceptance are separate.

| Case | Check |
|---|---|
| legacy, transient | Run one step with the original 18-key file and the new 29-key template. Compare complete VTK files. |
| half | Halve X traction in the template and rerun without rebuilding. Twice the displacement field must agree with the full-load field within relative L2 of 1e-8. |
| P1A | Roller supports on the three minimum faces. Mean end displacements of 5, -1.5 and -1.5 micrometres. Mean axial stress of 100 MPa. |
| P1B | Add a Z roller on the opposite face. Target displacements of 4.55, -1.95 and 0 micrometres. Mean stresses of 100 MPa in X and 30 MPa in Z. |
| P2A, P2B | Fixed X-min face. Check equality of complete static results, including the fallback with only transient disabled. Compare displacement with the transient control below. |
| shear | Use all six faces, 16 subdivisions and an added Z-min roller to suppress rigid translation. Check mean xy stress and tensor strain against 80.76923 MPa and 0.0005 within 1%. |
| groups1, groups2 | Apply 50 then 100 MPa with two groups and a database. The mean loaded displacement must double. The single-region final value must match P2A. The second problem uses two bonded cubes with different materials. |
| invalid | Reject conflicting modes, invalid face types, missing group or database paths and unsupported subdivisions with nonzero exit codes and specific diagnostics. |

Displacements are sampled at all VTK entries on the relevant undeformed
face, including coincident entries. Recover coordinates by subtracting
displacement at unit plotting scale. Stresses and strains are averaged over
all output entries. P1 uses 2% relative tolerances. For zero targets, the
absolute tolerances are 2% of the case's target axial displacement and 2 MPa.
Cross-platform comparisons use the original tolerances above for every VTK
file from a solved case.

### P2 reference under review

The supplied mean of 4.926 micrometres has a 0.5% tolerance. Keep its
pass/fail flag and relative error in measurements.json. A mismatch produces
a workflow warning. A successful workflow alone does not certify this target.
The observed maximum rounds to 4.926 micrometres and the observed mean to
4.855 micrometres. The independent regression check uses the mean and
maximum from a separate build of 2.1.0-rc1 (`4a17320`). The previous
one-step method is reproduced with dt = 1e-6 s and density = 1e-12 kg/m³,
chosen for this test because the original values were unspecified.

For the archived cube, selecting points within 1e-8 m of the **deformed**
maximum X returns four occurrences of just one corner at (10, 0, 10) mm.
Their average is about 4.925610 micrometres. At 1e-6 m the mask contains
all 144 samples. The diagnostic reports both and keeps the original
loaded face, recovered from POINTS minus Disp, for the acceptance test.

For the same comparison locally, set `BESLE_REFERENCE_BIN` to the absolute
path of the compiled 2.1.0-rc1 solver. Otherwise the local check uses the
current solver for the transient control, and reports that choice.

### Reproducing P2 from a stored result

Run `python tests/solver/p2_sampling.py path/to/Results.vtk` to inspect one
or more original P2 VTK files, with SI coordinates and unit plotting scale.
The reader checks the full undeformed mesh, allowing local permutations. It
reports the mean over 144 rows, 25 unique vertices, the area integral over
32 triangles divided by their area, the peak and the selections near the
deformed rightmost point. The exit code is 1 if a sample mean misses the
supplied criterion. The peak and narrow windows cannot satisfy this check.

When `BESLE_REFERENCE_BIN` is set, `run-config.sh` also runs P2A and P2B with
all triangles reversed, every other triangle reversed and all triangles
oriented outwards. Compare all five fields at the same local physical vertices
with the original VTK tolerances. The one-step reference grid uses the
independently compiled 2.1.0-rc1 solver in CI, densities of 1e-15, 1e-12 and
1e-9 kg/m³ and time steps of 1e-9, 1e-6 and 1e-3 s. It tests sensitivity to
unspecified inputs and cannot recover the original author's settings.
See `p2-controls/measurements.json` in each solver archive. These controls
are separate from the 109 acceptance decisions.

### Eight-rank P3 input check

Build BESLE-General and run it on the unchanged General.nml and OBJ files.
The probe calls the production reader, MPI broadcast, integration-point setup,
mesh and material-map readers, interface detection, discretization and
boundary-condition assembly. It checks 57 regions, 8,640 triangles, two
groups and 50 rows of loads per group. It stops before building H and G.
The independent `full-general.yml` workflow attempts the complete solve on
both platforms with the original mesh, boundary groups and 50 increments.
Check the jobs and `steps.json` separately from the input check. A failure
in MUMPS, including a memory shortage, cannot establish P3 acceptance.

### Numerical reproducibility

For a native x64 installation, run the packaged Validate-Windows.cmd.
The separate Windows 11 ARM64 probe checks the prerequisite failure path
when Microsoft MPI is missing. If checks/prerequisite.json reports
unsupported_missing_mpi, the machine could not run BESLE. This result
verifies only that setup did not leave an unusable application behind.
Only validation.json from a successful run on a native x64 client can
establish the corresponding Windows 11 desktop check.

The two x86-64 CI runners use the same OpenBLAS kernel
(`OPENBLAS_CORETYPE=Sandybridge`) with one numerical thread per rank. The
workflow keeps the original component and relative L2 thresholds. An extra
`auto-blas` run of the half-load case records CPU-selected behavior on
each host. Its current Linux and Windows fields must pass the same limits
as the fixed-kernel comparison. The standard launcher uses automatic
dispatch when no kernel is specified.

The earlier forced Haswell kernel led to a native crash on a Windows runner
with both the baseline and the updated executable. Automatic selection on
that runner used Cooperlake and completed the step. See the
[isolated controls](https://github.com/FelipeR1212/BESLE_v2.0/actions/runs/50089005810).
The CPU choice in this test workflow does not change the Windows installation.
The separate bounds-checked transient test exercises DRM row indexing in the
complete solver. It runs with automatic CPU selection on both hosts.

### Pre-extension regression check

CI also builds the solver from `3342582616c78ac9d42b4309bcf4118552a743bf`
on each runner. Use `BESLE_BASELINE_BIN` with an absolute path to that build
to enable this check locally. The static cube and first transient step at
full and half load use the original 18-key format on the baseline binary.
With a selected OpenBLAS kernel, both binaries also rerun the half-load case
using automatic dispatch. Compare the readers on each host with matched
arithmetic, original stress recovery and regional inversion. Separately,
compare the old strict results with the new defaults. Any failed strict
migration blocks the comparison job. The old automatic dispatch across
hosts remains a diagnostic. These migration checks are independent of
the installed numerical acceptance criteria.

### Input errors, replay and boundary constraints

`check_inputs.py` exercises the executable under MPI with missing, malformed
and inconsistent inputs. Each rejection must be nonzero and identify the
failure before producing a step or a result. The test checks all 29 settings
in both the log and the saved namelist, then replays the static case from
that record with a path containing spaces. The VTK must be byte-identical.

`check_constraints.py` verifies the imposed displacement component at each
applicable VTK sample. P2-A and the last step of the equivalent single-region
group problem must have identical VTK tokens except the title. The old
static cube has incorrect displacement at several edge vertices. Compare
its undeformed coordinates at the clamp to 1e-15 m, require zero displacement
there, and allow up to 1e-18 m roundoff elsewhere in coordinates and
displacements. All remaining tokens must be identical on the same machine.
All cross-platform tolerances remain unchanged.

On Windows, `check_launcher.py` runs the generated PowerShell launcher
against the same native solver and MS-MPI. It covers selector parsing,
a valid calculation, preservation of prior results, missing input files,
invalid process counts and a custom result directory. This check runs from
the build tree. Installer acceptance is a separate packaging step.

### MPI, sparse matrices and numerical acceptance

The solver and its probes use the Fortran MPI module. The optional
Cohesive_process source is linked only in the probe. Its two-rank test
exercises the paired static H/G blocks, a separating component, a second
assembly and fractional elapsed times. This does not qualify a full nonlinear
cohesive simulation for distribution. The eight-rank wide test transfers
269,485,056 doubles in both directions, with rebased displacements and
messages of at most 512 MiB. The small controls cover empty ranks, offsets
above 32 bits, sparse triplets and multiplication across empty rows.

The bounds test also builds a strict Release solver and a Debug solver with
bounds checks, signaling NaNs, integer sentinels and floating-point traps.
It saves logs, comparison results and exact compile commands. Two Release
builds also run a 10 x 10 x 1 mm integration control at subdivision 16
with and without fast math. This tests the existing integration method.

The dispatch folder separates the effect of bounds checking from changes
to fast math. For the same full-load first step it records ordinary Release
and strict Release on automatic and fixed Sandybridge kernels, and compares
strict Release to Debug. A separate forced Haswell run is gated on CPU support
for AVX2 and FMA. An incomplete run is a diagnostic failure and the installed
application keeps its automatic kernel. Retain the exit codes, solver logs,
host details, binary hashes and comparison reports together.

The reference runs store runtime.json with the CPU, the MPI launcher, linked
libraries or packaged DLLs, the installed Microsoft MPI file version on
Windows, and a record per case. A requested kernel and a kernel reported
by OpenBLAS are different data. An empty observed list means the kernel
could not be confirmed. The thread counts are environment settings.

Unpack the artifacts independently. Use the installed packaging-tests folder
for each of the two matching P0 configurations. The General directory should
contain general-linux and general-windows. To recompute the numerical review,
run this from the repository root with Python 3.10 or newer.

~~~bash
python3 tests/solver/acceptance.py \
  --linux solver-linux --windows solver-windows \
  --package current/packaging-tests --baseline previous/packaging-tests \
  --general general --output review.json
~~~

The command returns nonzero when any scoped criterion failed or lacks
evidence. Its numerical result alone does not authorize distribution.
Use the independent P2 face-mean results, the complete VTK comparisons and
P3 status alongside case execution counts. Paths refer to the extracted
artifacts. Keep the commit and artifact hashes with the report.

The full General test enables BESLE_TRACE_ASSEMBLY=1 to record two sets of
row summaries before MUMPS, even when factorization fails. Compare console
logs with `python3 tests/solver/compare_assembly.py linux.log windows.log`.
Only candidates independently recovered in both partitions are listed.
The first 4096 stored values below 1e-23 are logged for diagnosis. These
summaries can localize pattern changes but cannot prove solution equality.

### Offline checks of reference data and solver profiles

Use Python 3.12 and NumPy with the matching source tree. Keep the original
Actions ZIP names with the numeric artifact ID and a hyphen prepended.
Place the General, installed, controls, solver-linux and historical
`historico.zip` archives together in `data`. Unpack the solver-linux,
solver-windows and packaging-tests folders as for `acceptance.py`.

~~~bash
python3 tests/solver/check_reference_fields.py \
  --package current/packaging-tests --baseline previous/packaging-tests \
  --linux solver-linux --windows solver-windows --out checks/fields
python3 tests/solver/profile_matrix.py data checks/profiles
~~~

The first command checks the prescribed rigid modes of the shear cube,
samples the original P2 loaded face, separates the stress and strain
contributions in P0, and locates strict migration differences. Its exit
status concerns data integrity. The original VTK fields remain unchanged.
The constitutive calculation assumes the supplied Material_9 matrix and
tensor shear strains. It checks internal consistency only.

The matrix command verifies the recorded methods, inputs and executable
identities. It evaluates all pairs, including cross-profile comparisons
and P0 history when supplied. It returns 1 on any numerical disagreement.
Read `methods.csv` alongside `matrix.csv`. A fixed BLAS kernel alone does
not identify the regional method. These additional comparisons do not
alter the results or the thresholds of `acceptance.py`.

For builds with paired bar runs, add `--paired` to the profile matrix
command. This requires both profiles on the same host and executable at
each rank count, ten ordered solves, and identical input bytes within
each pair. It keeps the original 28 comparisons in a separate CSV and
computes all 91 comparisons across the 14 trajectories.

### Independent P0 diagnostics

With Python 3.12 and NumPy, place the archived Linux and Windows probe
ZIPs from `923f60c6db001e0ad3b353b5015bd9eeed176181` in a separate
directory called `probe`. Include the same-build `p0-history-a` and
`p0-history-b` archives in `data` alongside the current Windows package
and `historico.zip`. The commands below keep the probe results separate
from both installers.

~~~bash
python3 tests/solver/p0_precision.py probe/*-recovery-linux.zip checks/precision/linux
python3 tests/solver/p0_precision.py probe/*-recovery-windows.zip checks/precision/windows
python3 tests/solver/p0_crosscheck.py data checks/history --precision checks/precision
~~~

The first two commands solve each saved 15 by 15 system for the three
right-hand sides with exact fractions. They check every residual, interpolate
and average within each region, then round to binary64 for the VTK comparison.
The reference covers local stress recovery on the recorded inputs. It cannot
validate the continuum model, global assembly or time integration.

The last command verifies the recorded flags, runtime, input and VTK hashes
and compares every pair of 200-step histories on each Windows host. It exits
with status 1 for numerical disagreements. Inspect the two controls with
matched arithmetic separately from the source-to-installer comparison.
The optional trace totals compare stresses across runs with different BLAS
dispatch. The historical installer did not record its local equation systems.
The official historical comparison remains in `acceptance.py`.

### Archived a2e9bb2 exceptions

The two read-only analyses below use Python 3.12 and NumPy. Supply the
original candidate, P0 precision, combined 18/20, and 2.0.1 reference ZIPs
in that order. Use a fresh output directory for each analysis. Filenames
may differ. Digests are pinned inside the scripts.

~~~bash
python3 tests/solver/candidate_exceptions.py candidate.zip p0.zip grid.zip original.zip audit
python3 tests/solver/shear_audit.py shear-linux.zip shear-windows.zip systems --candidate candidate.zip
~~~

The first command reads the 109 recorded statuses and recomputes the
11 exceptions. Printed Linux 2.0.1 observables, full 2.1.1 VTK comparisons,
and the earlier Windows installer have separate roles. For P0 the signed
margin is the absolute discrepancy minus the allowed tolerance. The range
between the two independent local recovery traces measures sensitivity
to the choice of reference. It supplies no bound on modeling error.

The second command consumes the four-rank artifacts from the
[isolated capture](https://github.com/FelipeR1212/BESLE_v2.0/actions/runs/51996866740).
The workflow on the validation branch instruments Fortran only in its
disposable checkout. Never package an instrumented executable.
The original shear fixture leaves translation along Z unconstrained.
After scaling each column by its largest absolute coefficient, inspect
the numerical rank, rigid mode and left singular projection. The two
additional runs fix mean Z or first-node Z before field recovery and
absorb a load component along the least left singular vector. Report the
residual against the original right-hand side as well as the projected
one. Compare identical choices across systems. Within one system the
different choices need not have the same absolute Z coordinates.

The optional baseline comparison uses the unaltered four-rank outputs,
including the installed Windows program. For P2, distinguish the 96 local
values on the loaded triangles, the 144 VTK samples including adjacent
faces, and the area average after merging shared vertices. Both commands
exit successfully on complete replay of the evidence. Check the recorded
gate in the reconciliation output for acceptance.

## Free-Z shear integration and recovery checks

Build the solver and probe as in [mean-z.yml](../../.github/workflows/mean-z.yml).
Run `python tests/solver/mean_z_trial.py` from the repository root in a fresh
checkout. The unchanged shear input must select the datum by default on
2, 4 and 8 MPI ranks. The supported controls must retain the original solver.
At four ranks, test explicit `auto`, forced `mean-z`, diagnostic `legacy`,
changed load, winding, mirrored and refined meshes, and rejected combinations.
Run the normal regression with no environment override on the installed
program. Check the mean on the VTK rows independently of the solver's
collocation average. Archived acceptance reports keep their original status.

The datum requires one static increment, one region, free and unloaded Z
and five restrained rigid modes. A transposed solve identifies the component
outside the range of the matrix. Check the projection and the residuals
against both the original and projected right-hand sides. The 1e-5 limit
on the relative correction is dimensionless. The separate 1e-5 m gate on
mean Z displacement still applies to the unmodified VTK output.

The default single-region, linear static path now reverses the entire
deformed normal if its winding opposes the reference face. This includes
supported loads and grouped loads. Explicit legacy datum runs, cracks,
failure, transients and multi-region runs retain their old orientation.
The earlier c6cfa07 experiments used whole-vector reversal in every model.
Use the archived commits for exact replay of those experiments.

To repeat the longer tests, use a push matching the validation workflow
paths with `[recovery]` in its message. The P0 jobs run 200 steps on two
ranks under both mass options. P3 runs 50 loads on eight ranks with frontal
LU and verifies their residuals. `[p3]` selects just the General test.
Use `[linux-only]` together with `[p3]` to repeat that job on hosted Linux.
These builds do not exercise the installer.

### Independent verification

Use Python 3.12 with NumPy and SymPy. The following commands take unmodified
Actions archives, leaving the original 109 acceptance decisions untouched.

```sh
python tests/solver/p2_bounds.py > bounds.json
python tests/solver/p2_bounds.py --verify bounds.json
python tests/solver/mean_z_audit.py data shear-data audit-new
python tests/solver/normal_series.py data BESLE_Punto20_a2e9bb2.zip BESLE_Punto20_P0_a2e9bb2.zip series-new
```

Use unique artifact IDs as filename prefixes in `data`. Include the Linux and
Windows archives from the [datum](https://github.com/FelipeR1212/BESLE_v2.0/actions/runs/51999255273),
[corrected normals](https://github.com/FelipeR1212/BESLE_v2.0/actions/runs/51999981471)
and [mesh](https://github.com/FelipeR1212/BESLE_v2.0/actions/runs/52028332606)
runs. In `shear-data` place both [four-rank captures](https://github.com/FelipeR1212/BESLE_v2.0/actions/runs/51996866740).
The P0 and P3 comparison reads both P0 archives and the Windows P3 archive
from [the paired jobs](https://github.com/FelipeR1212/BESLE_v2.0/actions/runs/52027042278)
and the [Linux P3 retry](https://github.com/FelipeR1212/BESLE_v2.0/actions/runs/52027543141).
The source tree under `BESLE_ROOT` is the same in the corrected-normal,
mesh and P0/P3 runs. Check per-step tables for differences with older builds.

The P2 certificate is independent of both solvers. It uses exact rational
trial fields to bound the area mean on the undeformed loaded face of the
linear elastic clamped cube. Verification checks equilibrium, tractions, the
clamp, virtual work, elastic energies and the endpoints without refitting.
These bounds do not apply to the mean over VTK rows or to the peak. The
historical sample check and H8 area check remain separate.

### Fixed-reference interval diagnostics

Run these offline from a checkout with Python and NumPy. They read saved VTK
files and print JSON. They do not run BESLE, edit a result or alter acceptance.

```sh
python3 tests/solver/reference_intervals.py p2 P2A/Results/Results.vtk
python3 tests/solver/reference_intervals.py p0 past-fast/Results standard/Results
```

For P2 the checker freezes the 144 original face rows. It bounds the mean
of all candidate axial displacements within the component limits of this
specific VTK. The endpoints allow each row to move independently. A gap
to the guide rules out matching both under those assumptions. This is not
a continuum bound or an inference about the original sampling procedure.

For P0 supply two complete 200-step folders, each beside its two-rank
`BESLE.nml` (or `BESLE-used.nml` for a `modified-results` folder).
Check the provenance of the mesh and material separately. For each
directional failure with values x and y, the checker subtracts both allowed
radii from |x − y| using rational arithmetic on the binary64 inputs.
A positive gap means that no single value could match both references
at that position. A zero gap counts as contact. Overlap alone cannot
establish that either result is correct or that the relative L2 test passes.

Exit status 1 indicates that the original P2 mean or at least one directional
P0 step failed, even if every reported interval overlaps. Invalid inputs
raise an error. The test suite runs with `python3 -m unittest discover -s tests/solver`.

### P0 source, arithmetic and OpenBLAS controls

The Windows history job keeps eight native runs per machine in its original
report. Separate results under `dispatch/` keep the binary, inputs, two MPI
processes, library hashes and numerical threads constant within each pair.
The earlier source with fast arithmetic, the current diagnostic build with
the legacy methods and the current standard build each run for 200 steps.
Controls on Cooperlake and SkylakeX hosts request SkylakeX and Sandybridge.
On a Zen or Haswell host, the first request repeats its native kernel.
A repeat checks reproducibility but does not count as changing the kernel.
For other automatic selections the report records the missing pair.

To replay from the repository root with Python 3.12 and NumPy, supply an
empty output path and a data directory containing these unchanged ZIPs.

- The f338c96 Windows installer artifact 17153032615 renamed to `baseline.zip`.
- One `*-besle-2.1.1-windows-x64.zip` installer artifact with both
  `*-p0-history-a.zip` and `*-p0-history-b.zip` from its commit.
- Optionally an earlier installer artifact named `previous.zip`.

```sh
python3 tests/solver/p0_dispatch_check.py data results
```

Use `--native-only` to examine the original eight cases in pre-dispatch
evidence. The output includes the original per-row counts, a separate
location list grouped by step, region-local vertex and component, the
matched source comparisons and the installer comparison. The exit status
is 1 on any disagreement, or if a requested fixed comparison is missing.
The archive-to-installer row uses the original gate tolerances. A historical
match by a diagnostic build cannot approve the installed product.

For the supplied zero-Poisson material only, the stress change can be
decomposed into 200000 MPa times the change in tensor strain and the
change in constitutive residual. Both terms use the original stress
threshold in the diagnostics. Terms can reinforce or cancel. The counts
of terms exceeding the threshold need not add up to the observed failures.

### P0 local stress replay

The following two diagnostics read saved ZIPs with Python 3.12 and NumPy.
They never run a solver or change the acceptance reference. The recorders
only run on disposable checkouts in the validation branch. The replay tools
verify the original artifact digests. Keep the ZIPs unopened in this layout.

- Place the two `*-local-{linux,windows}.zip` archives from
  [run 52136842458](https://github.com/FelipeR1212/BESLE_v2.0/actions/runs/52136842458)
  and both `*-stress-series-{a,b}.zip` archives from
  [run 52137681553](https://github.com/FelipeR1212/BESLE_v2.0/actions/runs/52137681553)
  directly in `data/`. Prefix each name with its numeric artifact ID and a dash.
- Put the unmodified f338c96 artifact 17153032615 in `data/first/baseline.zip`
  and the f435722 artifact 17961284940 in
  `data/final/17961284940-besle-2.1.1-windows-x64.zip` for the series audit.
- Use a new output directory for each command.

```sh
python3 tests/solver/p0_inverse_check.py data step
python3 tests/solver/p0_series_check.py data series-a a
python3 tests/solver/p0_series_check.py data series-b b
```

Each command writes a final `summary.json` on completion. Status 1 with
that file means at least one comparison failed. This is expected for the
pinned data. A traceback or missing summary invalidates the replay.

The one-step test uses strict arithmetic with the pre-extension revision
3342582. The fourth case, auto-full, supplements the three migration cases.
Two sources, matched algorithms and the two independent mass/recovery
choices are compared on each host. The probe pairs test whether capturing
the inverse and the solution changed the VTK. The historical Linux program
does not link libgomp, which is excluded from the library equality check.
The exact inverse application uses the computed inverse, so it separates
its construction error from rounding in the matrix product. It cannot
attribute that construction error to one LAPACK call.

The series test uses the earlier fast build f338c96 and the Standard solver
from f435722, each with and without recording. The archived installer results
are separate endpoints. For the pinned run, the workflow and probe verified
the historical checkout before the probe reused the history key for binary
metadata. The recorder now keeps the revision under history_commit.
See `full_steps.csv` for numerical agreement and byte identity over 200 steps.

Both tests solve the recorded 15 by 15 systems with rational elimination,
check all residuals and independently reconstruct the six stresses from
the tangent equations and normal traction. The second derivation requires
the P0 material with E = 200 GPa and zero Poisson ratio. Rational arithmetic
extends through interpolation and averaging within each region. This checks
local recovery for the recorded inputs. The global simulation and material
model are outside that accuracy claim.

For steps 1, 13, 78, 79 and 172, `endpoints.csv` compares both archived
endpoints to each reconstructed field using the same archived stress
radii. Missing and extra violations are counted by row and component.
In `sites.csv`, the strain and residual terms use only the two archived
VTKs. They sum to the observed difference. The separate ten-term path
starts at the old archive and ends at the installed result. It includes
both rebuilds, recorder effects and the change of local equations. Terms
can cancel. The original local systems were never recorded. A residual
or a discrepancy in a rebuilt inverse alone cannot identify the cause
of every archived mismatch. Retain multiplicities in the count column.

## P2 native Linux and Windows comparison

Use Python 3.12 and NumPy from the repository root. The audit reads five
untouched GitHub Actions archives from one directory. Prefix each artifact
name with its numeric ID and a hyphen, and keep the .zip extension. The
SHA-256 values are pinned in `p2_native_check.py`. The output must be new.

```sh
python3 tests/solver/p2_native_check.py data p2-output
python3 tests/solver/p2_envelope.py path/to/P2A/Results/Results.vtk
```

| Run | Archive |
| --- | --- |
| [52157553416](https://github.com/FelipeR1212/BESLE_v2.0/actions/runs/52157553416) | 17994833481-p2-native-linux.zip |
| [52157553416](https://github.com/FelipeR1212/BESLE_v2.0/actions/runs/52157553416) | 17994919731-p2-native-windows.zip |
| [52158070737](https://github.com/FelipeR1212/BESLE_v2.0/actions/runs/52158070737) | 17995546656-p2-isolation-linux.zip |
| [52074328003](https://github.com/FelipeR1212/BESLE_v2.0/actions/runs/52074328003) | 17961284940-besle-2.1.1-windows-x64.zip |
| [51970640192](https://github.com/FelipeR1212/BESLE_v2.0/actions/runs/51970640192) | 17920797049-p2-published.zip |

The first two runs use revisions e35d90f and d17fbfb on the separate
validation/p2-native-d6550fd branch. They record 77 simulations, including
repeated cases. Linux 2.0.1 uses its Fortran configuration module with
the P1/P2 inputs. The strict build is repeated as the baseline. The other
three disposable builds change displacement averaging at constrained
vertices, normal orientation in static recovery, or both. The Windows
program keeps its production source. There are six archived installer
cases and four older transient controls. The rc1 eight-rank failure
produced no VTK and is documented in origin.json.

Check results in summary.json after a completed run. The pinned data
give exit status 1 because the six installed face means miss the guide
and some pairs intentionally compare different algorithms. Invalid input
raises an error. The P1 checks in p1.csv are mean controls only. Each row
of pairs.csv compares all VTK fields using the existing component and
global L2 limits. For quarter turns, the vectors, deformed points and
symmetric tensors are first returned to the original frame. Sample
positions in samples.csv remain in the actual frame of each run.

The single-file check expects the supplied P2 mesh at unit plotting scale
with a peak in the 4.926 micrometre rounding interval. It permits quarter
turns about X and uses the original face at X = 10 mm. It retains every
VTK row, including repetitions, for the guide. The largest possible
equal-weight mean of n entries without replacement is the mean of the
n largest values. The greatest mixed mean uses all copies of the peak
and the next largest value. Binary64 displacements are converted to
exact fractions before comparison. Both rounding endpoints are included
conservatively. The weight bound applies to normalized nonnegative
weights. These diagnostic bounds cannot identify the historical sampling
method or change the acceptance rule.

## Windows 11 desktop trial and installed P0 programs

The desktop test uses the original f435722 setup executable from
[run 52074328003](https://github.com/FelipeR1212/BESLE_v2.0/actions/runs/52074328003).
Keep Desktop-Test.ps1, Validate-BESLE.ps1, desktop-package.json and the five
config files with that installer. Run only on an authorized clean desktop.
It installs and removes a test copy, retains Microsoft MPI and preserves
the generated projects. Do not use the hosted switch on a client.

To check the resulting evidence offline with Python 3.12, use

```sh
python3 tests/solver/desktop_evidence.py Resultado_BESLE.zip
python3 tests/solver/desktop_evidence.py --hosted server-rehearsal.zip
```

The first mode requires Windows 11 x64, 64-bit PowerShell and confirmation
of both shortcuts. The second checks server data and cannot grant desktop
status. The reader cross-checks the effective loads, numerical profiles,
two MPI processes, 600 step digests and pre/post-uninstall inventories.
It validates internal consistency only. A desktop archive can contain local
paths. Inspect it before sharing. Keep raw project files on the host.

To compare the installed P0 programs offline, keep the nine original ZIPs
under their names in desktop-artifacts.json. Use Python 3.12 and NumPy.

```sh
python3 tests/solver/p0_installer_check.py path/to/raw new-output-directory
python3 -m unittest discover -s tests/solver
```

The code expects these inputs, including their archived run IDs and SHA-256
values. The two server rehearsals are [52162480721](https://github.com/FelipeR1212/BESLE_v2.0/actions/runs/52162480721)
and [52162688713](https://github.com/FelipeR1212/BESLE_v2.0/actions/runs/52162688713).
The [paired experiment](https://github.com/FelipeR1212/BESLE_v2.0/actions/runs/52162688820)
uses the unmodified installed executables on validation/desktop-f435722.
The first part of each three-part label identifies the installation order
on the host. The past-first host was AMD and the now-first host was Intel.
These two factors are confounded. The second part identifies the past
f338c96 or current f435722 package. The last part denotes the run.

| Run | Recovery | Regional mass | OpenBLAS |
| --- | --- | --- | --- |
| native, repeat | package default | package default | automatic |
| fixed | package default | package default | Sandybridge |
| legacy | legacy | inverse | automatic |
| stress | balanced | inverse | automatic |
| mass | legacy | ordered | automatic |

The last three runs are controls on the current executable only. The
installed Fortran and OpenMP runtime DLLs differ between the two packages.
Each loaded DLL is checked against its own package. A between-package
difference cannot be attributed to a source change alone.

The 26 series include two archived endpoints, 18 directly invoked series
and six runs via generated Windows helpers. Both server full-load series
are compared only with each other. The other series use half load.
See steps.csv and summary.json for 67 directional comparisons. The original
gate remains archive vs candidate. The historical executable reproduced
the archived 200 files byte for byte on the Intel host. The current
executable passed all 200 cross-host comparisons but still differs from
the historical archive at 68 stress entries across five steps.

The two orders of changing recovery and mass sum to the same observed
difference at every entry in sites.csv. The check uses exact fractions
of stored floating-point values. Counts in terms.json can overlap.
In intervals.csv a positive gap means the two component tolerance
intervals are disjoint. No interval test changes the original criterion.
The pinned comparison returns 1 with complete results for discrepancies.
Missing or malformed inputs raise errors. These experiments do not
reenact the original machine state or verify a Windows 11 x64 desktop.

### P0 dependency checks and numerical replay

Use Python 3.12 with NumPy. Supply the original Actions ZIPs directly,
prefixed by their artifact ID and a dash as in the manifests. The SHA-256
checks run before analysis. Each output folder must be new.

```sh
python3 tests/solver/p0_runtime_check.py data runtime
python3 tests/solver/p0_runtime_check.py data extended --previous earlier
python3 tests/solver/replay_109.py data gate
```

The first command needs the archive and candidate from
[desktop-artifacts.json](desktop-artifacts.json), plus all three files from
[p0-runtime.json](p0-runtime.json). The
[Windows Server 2022 experiment](https://github.com/FelipeR1212/BESLE_v2.0/actions/runs/52224744793)
used isolated copies on temporary runners. Each of the two installed
executables runs once with its own DLLs, five times with one file changed
and once with the other bundle, all on a fixed Sandybridge kernel. The
separate paired job runs both executables with both bundles on a single
host with automatic CPU dispatch. It also runs the current binary with
the previous mass and stress methods for both bundles. These controls
leave the distributed installer and default numerical methods unchanged.

For each of the 20 runs the recorder checks both MPI processes and hashes
all 200 outputs. Space is saved only when the entire hash map equals a
previous series within that job. The offline check rejects unmatched
references, extra files, wrong options and mismatches in sampled DLL paths
or digests. Swapping a file does not establish that it was loaded.
See `observed_on_both` in summary.json and the per-run lists in sources.json.
The primary archive-to-candidate comparison stays separate from all
diagnostic comparisons. The two fixed-kernel jobs may have different CPUs.

The optional second command adds the four original `pair-*` archives in
`earlier/` from [run 52162688820](https://github.com/FelipeR1212/BESLE_v2.0/actions/runs/52162688820).
The additional 12 comparisons pair three runs for each combination of
executable and dispatch policy. Compare the reported processor models
before interpreting cross-host results. The earlier monitor sampled
fewer runtime libraries.

The third command needs only the two installer ZIPs and the four ZIPs in
[replay-109.json](replay-109.json). Allow about 3 GB of temporary space.
The [solver outputs](https://github.com/FelipeR1212/BESLE_v2.0/actions/runs/52074327977)
come from f435722. The [50-step General outputs](https://github.com/FelipeR1212/BESLE_v2.0/actions/runs/52053776582)
come from 13160f1. These revisions have the same BESLE_ROOT tree
`0278f5b181ee031cf4c67a2566d63d882834ed03`. This is a replay of archived
outputs, with no solver runs. Read the original 109 checks in acceptance.json.
The 12 migration checks in migrations.json include six strict comparisons.
They are separate from those 109 checks. The workflow uses the strict
subset to decide the migration job. The earlier automatic dispatch is
diagnostic. See sites.json for one-based VTK rows grouped by step, region
vertex and tensor component. Stresses and constitutive residuals are in
MPa for this material only. Grouping preserves every original violation.

All three commands return 1 on numerical discrepancies in the pinned
data. A traceback or missing summary invalidates the analysis. Only the
original acceptance procedure determines the numerical gate.

For this dataset, all 15 library-only comparisons were byte-identical
over 200 steps. Both processes showed the changed GCC, Fortran, OpenMP
and quadmath DLLs. The monitor did not observe libstdc++-6.dll. On the
same AMD EPYC 9V74 host the two executables passed 194 of 200 comparisons
with either dependency set. Switching the two algorithms in the current
binary to the old settings did not reproduce the old executable.

The automatic dispatch runs used EPYC 7763, Xeon 8573C and EPYC 9V74.
The fixed dispatch sets used the first two processors plus EPYC 9V74
for the older program or Xeon 8370C for the current program. Each of
the three automatic comparisons of the current binary passed all 200
steps within tolerance. Its three fixed-kernel comparisons were also
byte-identical. The original archive-to-candidate result remains 195
of 200, with 68 stress differences across five steps.

In intervals.json each position is a step, one-based VTK row and stress
component. A positive gap is computed using rational arithmetic on the
stored binary64 numbers, including the two tolerance constants. It
means a single number cannot satisfy both reference intervals there.
Counting the union over the three host pairs gives 60 such positions
for the old automatic runs and 29 for the old fixed runs. Both counts
are zero for the current runs. The union does not count a repeated
position twice across host pairs. These are observations on particular
hosts and options. Neither the CPU alone nor a unique source change
can be identified as the cause from these comparisons.

### P0 stress-module cross-over

The [Windows Server trials](https://github.com/FelipeR1212/BESLE_v2.0/actions/runs/52227171628)
check the local postprocessor separately from changes elsewhere in the
solver. They used temporary builds and the unmodified archived installers.
For an offline replay with Python 3.12 and NumPy, put the two ZIPs listed
in [p0-module-data.json](p0-module-data.json) and the archive and candidate
from [desktop-artifacts.json](desktop-artifacts.json) in one directory.
Retain the numeric prefixes and supply a new output directory.

```sh
python3 tests/solver/p0_module_check.py data review
```

The command returns 1 for these pinned numerical discrepancies and writes
summary.json last. Exceptions or a missing summary invalidate the replay.
The standard acceptance checks remain unchanged.

| Job | Solver surrounding the module | CPU | Other unchanged object files |
| --- | --- | --- | --- |
| past | f338c96 | Intel Xeon Platinum 8573C | 20 |
| now | f435722 | AMD EPYC 9V45 | 21 |

Both hosts selected Cooperlake. Each job used two MPI ranks and current
packaged DLLs for all six runs. Within a job, compare the following steps.

1. The two shipped executables anchor the trial to the installer outputs.
2. Compare original-fast and original-strict to change the arithmetic
   settings of the original Response_S_S.f90 alone. In the past job the
   strict override also disables contraction. In the now job contraction
   is already disabled for both variants.
3. Compare original-strict and current-inverse to change the local source
   with the same arithmetic settings and the inverse method.
4. Compare current-inverse and current-balanced to change only the stress
   method, using the same executable, inputs and regional mass method.

The reader checks the SHA-256 digests of the original ZIPs and all new
outputs, the three build recipes per host, compile commands, object hashes,
observed DLLs on both ranks, inputs, logs and methods. The source manifest
pins the normalized CMake and module bytes. For the other Fortran sources
it pins the hash of a sorted JSON mapping from filename to SHA-256 of
file bytes, allowing either LF or CRLF checkout line endings.

The past job matched the historical 200 VTKs byte for byte in the
shipped-past and original-fast cases. Only the local method comparison
reproduced the same 68 out-of-tolerance positions across the five steps
in that job's sequence of individual changes. The largest relative deviation
of the signed method change from the signed archive-to-candidate change
was below 0.00189 at those positions. See method_relative_gap in sites.csv.
The now job's method comparison had 83 violations, including 57 of those
positions. Host and upstream revision both vary between jobs. Neither
can be singled out from a comparison of the two jobs.

Both method comparisons kept all 864,000 displacement entries unchanged.
The balanced series on each host passed the 200-step comparisons against
the installed candidate within the existing limits. The independent
archive-to-candidate check continues to fail at steps 1, 13, 78, 79 and 172.

Read positions.json for the exact step, one-based row and component of
each stress violation. In summary.json, shared, missing and extra refer
to that set relative to the archive-to-candidate comparison. In sites.csv
the seven signed differences along each path telescope between those
endpoints using exact fractions of the stored binary64 values. The
bridge terms can include multiple changes. Only the three local contrasts
above isolate a single change of settings, source or method within a job.

The constitutive check applies only to the supplied material at zero
Poisson ratio. It compares the stress in MPa to 200000 times the tensor
strain for all six components. It uses each series' own stress to form
the comparison radius. The split of the archival stress difference into
strain and residual terms uses the archived stress radius for both terms.
These checks diagnose consistency. They do not replace the acceptance
reference or establish physical accuracy of the entire solver.

### First-step migration and local scaling controls

Run the offline reader with Python 3.12, NumPy, SciPy and threadpoolctl.
The directory must contain the two solver ZIPs from replay-109.json and the
four original trace ZIPs from migration-inputs.json, with numeric prefixes.
Use a fresh output directory. The basic command uses the local BLAS default.

```sh
python3 tests/solver/migration_factors.py data review
```

On compatible x86-64 hosts with AVX and a dynamic OpenBLAS build, add
`--also-sandybridge` to repeat the local experiment with that kernel.
The script checks the loaded backend in each worker. Expect exit 1 with
summary.json for the four archived failures. An exception or a missing
summary invalidates the run. No changes to any historical file, solver,
user settings or acceptance checks are needed.

* migrations.csv compares the archived VTKs using the existing comparator
  and verifies the saved results independently. Six strict checks control
  the migration job. All twelve are outside the installed 109 checks.
  The matched columns use the corresponding math profile and legacy methods
  on the current sources. They do not describe the current defaults.
* inventory.csv identifies all 30 VTKs. The standard full-load job saved
  stdout only, so its two OpenBLAS records are unavailable. dispatch.csv
  compares the 50 MPa jobs with the same inputs and different dispatch.
  Signed terms for failing automatic comparisons are in dispatch_terms.csv.
* locations.csv groups identical rows at one undeformed vertex within a
  region. The material split uses the actual zero-Poisson P0 stiffness.
  paths_MPa.csv decomposes each archived change with signed exact fractions
  before exporting. A bridge includes any mismatch to the instrumented
  job. Only the two strict Linux failures have both endpoints identical
  to the respective primary probe outputs.
* The two trace runs use different host pairs. Each provides 12 batches
  of 480 systems with three right-hand sides, two regional mass methods,
  three loads/dispatch settings and two platforms. Of the 24 batches, 21
  have distinct weights and equation data. See batches.json for hashes.
  The primary record also includes the computed inverse. Both experiments
  retain rational arithmetic through the projection, converting to binary64
  once for comparison. The primary one checks a second kinematic derivation.
* factors.csv and totals.csv report a local two-by-four experiment. The two
  algorithms are DGETRF plus DGETRI with 15 work entries followed by an
  ordered matrix product, and DGESV on all three right-hand sides.
  The four scaling choices are none, normalization of the rows, scaling
  of the stress columns, and both as in the current solver. Apply column
  scaling first and convert the first six unknowns back to stress units.
  Compare 1,440 rows by six stresses against the same rational reference
  for each batch, with the original absolute and relative component
  thresholds. Counts include duplicate rows and repeated input batches.
  These are local stress diagnostics, independent of the full VTK decision.
* inverse_check.csv uses a fixed mapping by case. It compares recorded
  inverses from automatic jobs with local automatic dispatch and fixed
  jobs with the optional Sandybridge worker. Byte equality is measured
  separately from the maximum absolute error of projected stress. The
  operating system listed for each trace is the source of its matrices.
  The local worker does not execute a Windows binary or launch MPI.
  Output counts can depend on the local library and CPU.

### Native first-step controls on Linux and Windows Server

The [isolated workflow](https://github.com/FelipeR1212/BESLE_v2.0/actions/runs/52390326961)
rebuilds the historical solver at 3342582 with its fast and strict options
and the candidate with its existing options. For each build it retains
both the original executable and one instrumented executable. Only
Response_S_S.f90 is replaced in the instrumented builds. Its compilation
uses strict arithmetic, including in the historical fast build.
The latter transition can therefore change both code and compiler options.
The [initial Linux job](https://github.com/FelipeR1212/BESLE_v2.0/actions/runs/52389215080)
is kept separate. The Windows job in that first run stopped at a line-ending
check before the numerical trials. The second attempt lacked the cmp
utility on Windows. The corrected script uses Python to compare restored
files byte for byte against copies of the original checkout.

For an offline check with Python 3.12 and NumPy, put the ZIPs listed in
migration-native.json and the two solver ZIPs from replay-109.json in one
directory. Keep their numeric prefixes. The output directory must be new.

```sh
python3 tests/solver/migration_native.py data native-review
```

Each job runs 72 single-step cases with two MPI ranks. The current solver
uses two regional mass methods. Together with the two historical builds
these give four groups. The three loading and OpenBLAS settings each run
six variants per group. Stock and legacy anchor the comparison. Four
traced methods then change only the local stress calculation, using the
same instrumented binary within each group.

The reader checks archive digests, object inventories, compilation flags,
both ranks, BLAS library hashes, VTK geometry, input files, logs, and the
byte identity of the local equations and weights across the four methods.
It reconstructs the stress reference by two rational methods using the
recorded systems. Duplicate systems within a job can share a reference.
The native projection is checked against the saved VTK. Rows labelled
stock and legacy in the accuracy tables use the group's reference for
context. Only the four instrumented methods have recorded local equations.

Read the migration tables for the archived decisions, their reproduction
with newly built executables, and the comparison after applying the
balanced module to the historical build. The shared, missing and extra
columns compare sets of field, row and component positions. A numerical
pass and a byte match are separate properties. The tables in initial/
are the first Linux job. The summary keeps all historical failures, even
when the balanced comparisons succeed. Expect exit 1 with summary.json.
An exception or an absent summary means the verification is incomplete.
These runs do not approve a release or replace a Windows 11 desktop test.

The contributions tables split the signed change in each affected VTK
entry using rational arithmetic on the stored values. For stress the unit
is MPa. Read each path from the archive through the historical rebuild,
the module and compiler switch, instrumentation, scaling at fixed inversion,
the solution method at fixed scaling, remaining differences to the current
stock executable, and the current archive. The first and last terms expose
any difference from the original hosts. Only the two method steps compare
recorded identical inputs in the same executable.

In the pinned main run, the two unmodified executables passed 6 of the
12 comparisons. The archived pair passed 8 of 12. All 12 previously
failing field positions recurred. Six additional positions were recorded
in the two Windows automatic half-load comparisons at the same region-7
vertex. The archived Windows logs report Zen and the new logs report
Cooperlake. Several host properties can differ between runs. The current
stock solver stayed within the original tolerances against its archived
outputs in every case. The older solver with the balanced recovery module
passed all 12 comparisons against the current stock solver.
Each scaled method had zero pointwise excesses against the local rational
reference across 207,360 stress entries. These controls preserve all
archived decisions and count repeated VTK rows.

### Joint review of the P0 and P2 failures

Run from the repository root with Python 3.12, NumPy and about 3 GB of
temporary space. Use a new output directory and original ZIPs with their
numeric prefixes. This reads archived outputs without executing binaries.

```sh
python3 tests/solver/point20_crosscheck.py data review
python3 -m unittest discover -s tests/solver
```

| Inputs in data | Source |
| --- | --- |
| Four solver and General archives | replay-109.json |
| Historical and current installer | archive and candidate in desktop-artifacts.json |
| 17986858456-stress-series-a.zip and 17986987962-stress-series-b.zip | [recorded P0 systems](https://github.com/FelipeR1212/BESLE_v2.0/actions/runs/52137681553) |
| Migration probes for Linux and Windows | artifacts in migration-native.json for run 52390326961 |
| 17994833481-p2-native-linux.zip | [P2 Linux](https://github.com/FelipeR1212/BESLE_v2.0/actions/runs/52157553416) |
| 17995546656-p2-isolation-linux.zip | [P2 Linux controls](https://github.com/FelipeR1212/BESLE_v2.0/actions/runs/52158070737) |

The first step runs replay_109.py unchanged. The exit code is its original
decision, including any separate migration failures. Expect exit 1 on the
pinned inputs. Check the top-level summary.json for completion. An exception
or missing summary means the review is incomplete. The authoritative
numerical result stays in gate/acceptance.json. None of the diagnostics
changes the package, references, thresholds or acceptance logic.

#### Local P0 sensitivity

For each of the 13 region, vertex, step and component combinations, retain
all 68 VTK row occurrences. Verify both endpoint values and row positions
against the full replay. The instrumented history and standard runs on
two Windows hosts give four sets of local matrices, loads and projection
weights for each step. The original installer runs did not record their
systems. These four observations define a sensitivity experiment.

Center the interval on the first observation. For each scalar use its
largest absolute difference from that observation as the radius. Allow
all scalars to vary independently, including all interpolation weights.
Use rational arithmetic on the binary64 inputs. Write A and B for the
central system, D and F for the respective nonnegative radius matrices,
and X for the exact central solution. With entrywise absolute values,

```text
K = |inverse(A)| D
H = |inverse(A)| (F + D |X|)
|delta X| <= H + K |delta X|
```

The positive scaling vector s uses 200 GPa for the six stress components
and one for the other nine entries. Require q = max((K s) / s) < 1.
This gives a contraction for every matrix in the box and bounds each
solution column. Check the resulting upper bound U by verifying
H + K U <= U entrywise. Propagate U through the weights, including the
product of both radii, and average inside the region. An independent
traction and tangent calculation checks each observed solution.

In p0/sites.csv a positive reference_gap_MPa separates the entire projected
interval from the historical comparison interval. The historical radius
gets an extra binary64 ulp in this exclusion check only. A nonnegative
candidate_margin_MPa places the entire interval within the original
radius around the current output. Both margins use the historical
reference to calculate that radius. These are local exact-solution bounds
for the recorded input box. They cannot establish the unknown original
inputs, bound floating-point implementation errors on every CPU, or
certify the global simulation.

The extra_stress.csv table keeps two separate one-step comparisons for
each affected case. One uses archived results and one uses unmodified
native rebuilds. For each loading and BLAS setting, the sensitivity box
uses the eight corresponding balanced probes across four build groups
on both operating systems. Counts include repeated rows and comparisons.

#### P2 means and global norm

The nominal mesh has 96 rows belonging to the 32 equal-area triangles
on the loaded face. A further 48 occurrences on adjacent triangles
lie on that plane. If F and E denote those two group means, the guide
uses S = (2 F + E) / 3. The area mean on the nominal mesh is F.
See p2/installed.csv. Two distinct means alone can coexist, as tested
with artificial data in test_point20_bounds.py.

The two cross-platform P2 checks use fixed Linux n4 results. The following
exclusion uses the same BESLE numeric layout, the required original-face
counts, both mean checks and the global relative L2 criterion. It does
not need the per-component limits. See p2/linux.csv.

1. Let B be the permitted absolute norm over all 11,919 numeric tokens.
   Compute the reference sum of squares exactly. Enlarge the relative
   limit by a factor of 1 + 1e-9 and round B upwards in units of 1e-12.
   With binary64 unit roundoff 2^-53, even 50,000 sequential operations
   give a relative accumulation bound below 6e-12 for nonnegative sums.
   Underflow contributions are negligible at this scale. The mixed VTK
   norm includes coordinates, stresses, displacements and integer indices.
2. A coordinate in POINTS minus Disp can move by at most 2 B plus
   rounding. The nearest excluded plane is 0.0025 m away. No new row
   can enter either X mask. Both masks require 144 rows, fixing their
   membership. Integer cell indices cannot change within B.
3. A nominal triangle has edge components bounded by h = 0.0025 m
   and determinant magnitude h squared. If each edge component changes
   by at most t h, expanding the determinant gives a relative area
   change of at most 4 t + 2 t squared. Call this bound rho, allowing
   1e-12 for arithmetic. If the new area mean is at most A, its equal-row
   surface mean is at most A + rho times the mean of |new Ux - A| over
   the 96 rows. Bound this last mean by the original mean absolute
   distance plus B/9 using Cauchy-Schwarz. Outward allowances of 1e-15 m
   cover floating-point evaluation of coordinates and mean thresholds.
4. Let d be the change in the 144-row mean and r the change for the
   96 surface rows. The other 48 rows must change by 3 d - 2 r on average.
   Their combined squared norm is at least 144 d² + 288 (d - r)².
   Apply this to Ux and to the X coordinates, using the strict 1e-10 m
   face mask to bound their difference. Compare the resulting lower
   bound to B² with rational arithmetic. A ratio above one excludes
   simultaneous agreement for that reference. A lower ratio is inconclusive.

For the pinned n4 references, assuming a norm at most B = 8.77733e-7
forces a lower bound above 9.059e-7, which contradicts that assumption.
The result is conditional on the specified reference and layout.
The extra_faces.csv table repeats the calculation for 36 other Linux
comparisons at two, four and eight ranks. The current_pass column measures
all VTK fields against the actual installer. The exclusion column tests
the two mean requirements jointly with each fixed norm limit. The two
columns answer different questions. These extra comparisons stay outside
the 109 decisions. No inference about the original author's sampling
procedure follows from the peak value.

### Offline comparison for the Windows desktop test

The original desktop ZIP contains the installation records and hashes.
The VTK files stay in the generated projects. Keep the entire test directory.
Open VERIFICAR_BESLE.html locally, choose that directory and save
Comparacion_BESLE.json. The page reads the 16 evidence files and the
604 result files selected by their inventory entries. It has no network
requests. The output JSON omits local paths and includes the hashes of
estado.json, validation.json and antes.csv. The original Resultado_BESLE.zip
can contain local paths. Review it before sharing.

To check a pair of files offline, run

```sh
python3 tests/solver/desktop_pair.py Resultado_BESLE.zip Comparacion_BESLE.json
```

A complete check reports the local results and the two historical decisions
separately. An exit code of 1 with a complete summary preserves outstanding
numerical failures. A missing or inconsistent record raises an exception.
The pair check verifies consistency and provenance within the supplied data.
It cannot authenticate a machine or independently read the local fields.
Only a Windows 11 x64 client test with both shortcuts confirmed can provide
desktop evidence. The reader never marks the full 109 checks as evaluated.

For development, use Python 3.12 with NumPy. Place the original Actions
ZIPs for archive, candidate, server1 and server2 in data with the filenames
and SHA-256 hashes recorded in desktop-artifacts.json. The first three are
needed for the build. Node.js 22 or newer is used only for the two automated
rehearsals. Allow about 1 GB of temporary space for each sequential run.
Use fresh output paths.

```sh
python3 tests/solver/desktop_review.py data VERIFICAR_BESLE.html
python3 tests/solver/desktop_rehearsal.py data server1 check1 --html VERIFICAR_BESLE.html
python3 tests/solver/desktop_rehearsal.py data server2 check2 --html VERIFICAR_BESLE.html
```

The builder verifies each source ZIP, validates the mesh connectivity and
packs the complete numeric VTK stream in comparator order as little-endian
binary64, including indices and header numbers. The reader checks each
reference block after decompression and binds the measured VTKs to the
manifest and both inventories. It rejects an incomplete project. Each
tree uses the component tolerance and whole-tree L2 limit in acceptance.py.
Per-step diagnostics are recorded independently. Up to 100 component
locations per comparison are kept, with one-based row and component numbers.

| Comparison | Reference |
| --- | --- |
| original, 100 MPa, reproducible | Full-load server1 run of the same package |
| mitad and normal, 50 MPa | Archived edited series from f435722 |
| profiles | Standard versus reproducible at the same 50 MPa |
| archive | Historical f338c96 edited series versus the local Standard run |
| Quick, P1A, P2A, P2B | Quick and two-rank installed cases in f435722 |
| pair | Local P2A versus local P2B |

A separate load check extends the displacement check in check_cases.py
to both profiles at all 200 steps. It reports the largest relative L2
difference between the full displacement and twice the half displacement.
It never doubles stresses. The original P2 guide uses 144 samples, while
the area calculation integrates 32 triangles. The peak is diagnostic.

Both server rehearsals use retained data. The first also supplies the full-load
reference, so that comparison is a self-check. Each rehearsal has its own
600 transient VTKs. The four short control files are restored from the
candidate ZIP only when their sizes and hashes exactly match the recorded
inventory. The automated test runs the same numeric JavaScript module as
the HTML, compares all ten decisions, counts and global norms with
tools/compare_vtk.py and checks the P2 measures with p2_sampling.py.
It also checks malformed or incomplete inputs. These tests do not exercise
a browser's folder chooser, installation dialogs or desktop shortcuts.

### Desktop reader browser regression for c2db755

Use the four original ZIPs described above, with Python 3.12, NumPy,
Playwright and installed Chrome and Edge. No installer runs. Pass the
unpacked HTML file or omit the last option to rebuild from the ZIPs.

```sh
python -m pip install numpy==2.2.6 playwright==1.56.0
python tests/solver/desktop_browser.py data browser-evidence --html VERIFICAR_BESLE.html
```

The browser test is tied to the c2db755 reader. The original ZIPs on
Actions have limited retention. Keep offline copies with their original
names and SHA-256 digests. The hosted job requires those artifacts to be
available. After expiration, use the same command with the offline copies.

Each browser selects both server directories using its file input, with
the page offline. It must reject an incomplete directory and an altered
VTK, recover with the correct directory, show both historical failures,
save the expected JSON once and hide the previous result after a failed
reselection. The test compares the full download to the independently
checked Node output, then checks its binding to the original records.
It checks 390 and 1366 pixel layout widths. The summary distinguishes
complete HTML byte identity from matching program bytes and decompressed
numeric data because gzip encoding can vary by system.

Success exercises headless browser behavior on two stored datasets. It
does not exercise a human interaction with the operating system dialog,
the installation shortcuts or a physical Windows 11 x64 computer. The
historical comparison outcomes and the 109 decisions are unchanged.

### Rebuild audit and browser output on 22dfd46

For an offline repeat, use Python 3.12 and NumPy. Put the original ZIPs in
one directory with the exact numeric filename prefixes. Allow 3 GB of
temporary space and use fresh output paths.

| Evidence | Files |
| --- | --- |
| Solver and full General results | Four ZIPs from replay-109.json |
| Installation and browser references | archive, candidate, server1 and server2 from desktop-artifacts.json |
| Rebuild | solver-linux, solver-windows, candidate and windows11-arm64 from rebuild-22dfd46.json |
| Browser evidence | Original browser-evidence ZIP from rebuild-22dfd46.json or the pinned five-JSON subset in desktop_portability.py |

```sh
python tests/solver/desktop_portability.py data VERIFICAR_BESLE.html portability.json
python tests/solver/repeat_build.py data checks
python -m unittest discover -s tests/solver
```

The first command uses the HTML shipped with the c2db755 desktop test.
[The Windows browser run](https://github.com/FelipeR1212/BESLE_v2.0/actions/runs/52440874836)
built a file with a different SHA-256. Changing only the operating system
byte of each of the 604 gzip headers from 3 to 10 in memory reproduces
the Windows digest. The parser checks each inflated block, the program and
the complete downloads for both browsers and both server datasets.

The second command evaluates f435722 and 22dfd46 independently. It returns
1 on these inputs because the original numerical failures remain. Require
a complete checks/summary.json and both acceptance.json files. An exception
or absent summary invalidates the check. The two runs re-use the same
f338c96 historical reference and both 50-step General archives from 13160f1.
The solver source tree is identical in 13160f1, f435722 and 22dfd46.
The two installer files and installed solver binaries have distinct hashes.
The original Windows desktop package remains pinned to f435722.

Read files.csv for VTK comparisons by relative path. Only the dated folder
of the launcher backup is matched by role. P0 and P2 are subsets of the
installer results. The auxiliary mesh is compared byte for byte. A missing
forced Haswell result stays missing. The code checks the failed process log,
exit status and matching inputs for the completed Sandybridge run. This
optional diagnostic ran on the standalone Windows solver job.

Read kernels.csv for 60 first-step pairs, with both comparison directions
and site details in kernel_sites.csv. Each group uses four recorded runs,
two MPI ranks and 50 MPa. The automatic selection was Cooperlake on the
original Linux job and the new Windows job. It was Zen on the original
Windows job and the new Linux job. The fixed runs used Sandybridge.
Methods baseline and baseline-strict used earlier sources. Methods
fast-match and matched-strict ran the historical algorithms on current
sources. Only current uses the default balanced stress recovery and
ordered mass solves. There are six unordered pairs per selection and
method. Pairs share data. These observations do not isolate CPU, library,
host and compiler effects or certify an entire trajectory.

### P0 kernel switches and the two stages of inversion

Keep the original ZIP names, including their numeric prefixes. Put the
archive and candidate from [desktop-artifacts.json](desktop-artifacts.json)
and all five files from [p0-kernel-trials.json](p0-kernel-trials.json)
under `data`. Both commands need fresh output directories. The first
requires NumPy. The second also uses SciPy, threadpoolctl and an x86-64
machine supporting AVX, AVX2, FMA3 and AVX512_SKX. The local run used
Python 3.12, NumPy 2.3.5, SciPy 1.17.0 and OpenBLAS 0.3.30.

```sh
python3 tests/solver/p0_kernel_pairs.py data windows
python3 tests/solver/p0_kernel_stages.py data local
```

**Windows records.** Expect exit 1 and a complete windows/native.json.
The historical comparison still fails at steps 1, 13, 78, 79 and 172.
The 68 stress entries represent 13 combinations of step, region-local
vertex and tensor component. The reference side sets the tolerance for
each pair. In pairs.csv, shared, absent and additional refer to sets of
(step, VTK row, component) relative to those 68 entries. The relative L2
limit applies to the full series. Step counts also test each step alone.

* Each switch compares two 200-step series on one host with the same
  executable, input, loaded libraries, two MPI ranks and one BLAS thread.
  There are five switches per build. Requesting Zen when the automatic
  choice was Zen tests repeatability separately. Keep the original
  processor and kernel names in native.json. A matching kernel name
  across two computers does not establish matching execution.
* Under standard settings all five switches pass. Three pairs differ
  at the byte level. With historical arithmetic and methods, switching
  to Sandybridge on the same hosts gives 115, 115 and 153 excess entries.
  Switching from Cooperlake to SkylakeX gives byte-identical files on
  both hosts. The strict builds of both source versions using historical
  methods also match byte for byte on each of the three hosts.
* contrasts.csv compares automatic dispatch with Sandybridge at the 13
  archived sites. paths.csv gives signed differences divided by the
  archived tolerance, using the automatic runs only. The first six terms
  from archive_to_history through standard_to_candidate sum to total.
  Arithmetic on the earlier source followed by the strict source switch
  gives the same sum as the first two internal terms. Likewise mass change
  before stress recovery gives the same sum as recovery before mass change.
  Each identity is checked with exact fractions before export. The earlier
  fast build lacks the explicit contraction flag on the later fast build,
  so source_fast includes that difference. Counts of large terms depend on
  the order. There is no balanced fast build in this experiment.

**Local replay.** The second command exits 0 on a completed experiment
and writes local/summary.json. This has no effect on acceptance. The two
instrumented historical rebuilds recorded 480 local systems at each of
the five steps. The original installed reference did not record those
matrices. The host labels a and b apply only within the trace run.

* Each worker verifies its actual OpenBLAS kernel and thread count.
  workers.json records hashes of inputs, libraries, LU factors, pivots
  and outputs. One worker per kernel runs DGETRF. Each DGETRI worker
  consumes all three saved factorizations with a workspace of 15 doubles.
  identical.csv counts whole matching arrays per batch. Each element has
  three right-hand sides. All 4,800 pivot vectors match across kernels.
* fields.csv compares 33 calculations per batch with a rational solution
  checked by a second kinematic construction. Inverse-exact-product uses
  the nine kernel pairs and exact multiplication by the saved loads.
  Applying each recorded Windows inverse also checks the integer-based
  projection against the separate Fraction implementation. The remaining
  24 controls use the eight methods of migration_factors.py per kernel,
  including the ordered floating-point product for the inverse methods.
  Interpolation and regional averaging stay exact until binary64 export.
* For each method and kernel choice there are 86,400 scalar comparisons
  including repeated rows, over two traces. The radius uses the local
  exact stress rounded to binary64. Row and column scaling together give
  zero excesses for both the inverse and direct methods on all kernels.
  Unscaled DGESV has 92, 86 and 85 excesses for Sandybridge, Haswell and
  SkylakeX. These comparisons use the same recorded inputs throughout.
* In contrasts.csv, change the indicated stage from left to right and
  hold the other at fixed. The interaction is the difference of the two
  DGETRI effects as DGETRF moves from left to right. sites.csv and
  field_sites.csv preserve signed values at the archived positions only.
  Each trace contributes its own set of 68 positions.
* The local Haswell pair reproduced 2,400 complete inverses recorded
  under Windows Zen. The SkylakeX pair reproduced all 2,400 recorded
  under Windows Cooperlake. These are observed byte matches on these
  inputs. They do not equate the platforms or validate forcing a kernel
  in an installed application. Other numerical libraries may differ.
