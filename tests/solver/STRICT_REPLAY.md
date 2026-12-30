# Checking a strict P0 archive

This is a diagnostic for the box example from commit
`3342582616c78ac9d42b4309bcf4118552a743bf`. It runs one current BESLE executable
twice. It leaves the old project untouched. It does not change the installed
launcher, the numerical defaults, or the acceptance workflow.

## Reproduce one project

Use the repository root, Python 3.12, a trusted current 2.1.1 executable and its
compatible MPI launcher. On Windows use the absolute paths of the installed
`BESLE.exe` and Microsoft MPI `mpiexec.exe`. Keep the executable's DLLs together.
On Linux use the Release build and the matching MPI implementation.

```sh
python3 tests/solver/strict_project.py "$ARCHIVE" "$NEW_DIRECTORY" "$SOLVER" "$MPIEXEC" --case half --steps 200
```

The output directory must be new and outside the archive. The original archive
must contain its 18-key `BESLE.nml`, `Mesh/Box/Transient.dat`,
`Material/Data/Isotropic/Material_9.dat`, a complete `BESLE.log` and
`Results/Results_1.vtk` through the requested last step. The only supported
lengths are 1 and 200. Both use the original 200-step input. The shorter
run uses a process-level stop after step 1. For an example, extract the
`half/reference` directory of the corresponding native series artifact.
One-step projects come from `baseline-strict/<case>` in the solver artifacts.
A log must identify two ranks, both OpenBLAS kernels, the ordered steps and
successful termination. Preserve the provenance of your archive separately.
Its contents alone cannot authenticate the compiler or source revision.

| Case | Face 2 amplitude | OpenBLAS selection | Current input |
| --- | ---: | --- | --- |
| legacy | 100 MPa | Sandybridge | Original 18 keys |
| half | 50 MPa | Sandybridge | Current template |
| auto-blas | 50 MPa | Automatic | Current template |

Run a fixed kernel only on a compatible x86-64 host with AVX and an OpenBLAS
build supporting that kernel. A changed or missing kernel is an error, including
in automatic mode. The tests set one numerical thread per rank and clear
inherited BESLE and OpenBLAS overrides in the child processes.

* `current/` uses the normal ordered mass solve and balanced stress recovery.
* `replay/` uses the old inverse methods through `BESLE_DRM_MASS=inverse` and
  `BESLE_STRESS_RECOVERY=legacy` in that child only. The loads and input files
  are the same as in the current run.
* `migration.json` records both comparisons, file hashes and the direct decision
  in `migration_status`. The command succeeds only if **both** checks pass.
  An incomplete run without that file cannot establish either result.

Each check uses the untouched reference on the left, all 29,775 numeric tokens
per step, a component limit of 1e-9 + 1e-6 times the absolute reference and
a relative L2 limit of 1e-10. The L2 for the entire series uses the sums of
squares over all steps. A small L2 does not cancel a component failure.
Byte equality is recorded separately. Replay only measures reproducibility
of historical outputs. It does not establish physical accuracy.

## Check the archived native experiment offline

The supplementary workflow `strict-series.yml` exercises archival replay.
Its job conclusion covers replay. The normal migration decisions remain in
the job summary, the JSON records, and the separate solver workflow. The
one-step and 200-step comparisons have different scopes.

Use an extracted collection of artifact ZIPs and the matching `manifest.json`
from the evidence package. Keep the ZIPs intact and use fresh output paths.
The offline reader uses Python 3.12 and NumPy. It verifies hashes, inputs,
compilation profiles, loaded libraries, the two ranks, step counts and the
native comparison results before writing its final summary.

```sh
export OPENBLAS_NUM_THREADS=1
python3 tests/solver/strict_review.py "$DATA" "$MANIFEST" "$OUT/series"
python3 tests/solver/strict_history.py "$DATA" "$OUT/history" --manifest "$MANIFEST"
```

The manifest binds the two native series and the two solver archives to
runs 52640910971 and 52640910826 of revision 10f88fb. Previous inputs are
pinned in the source. Each inventory is copied into the corresponding
`summary.json`. A completed review reports observed failures as data.

Read `pairs.csv` by comparison type. Direct migration and replay use the same
historical reference for each case. Platform and dispatch pairs vary the OS
or the selected kernel. The two installed packages are f338c96 and 4d44395.
Only compare their edited 50 MPa cases with series at that load. Host,
toolchain and package differences can coexist. These pairs cannot isolate
one cause. The historical executable's observations are distinct from the
compiled 3342582 references and from the public 2.1.0-rc1 installer.

`steps.csv` counts every failing numeric entry. `locations.csv` groups rows
with identical values by step, region vertex, field and component. A positive
gap is a conservative lower bound on separation between admissible intervals
at the two stored values. An overlap alone cannot demonstrate agreement.
For the diagonal Material_9 case, the stress change is split into 200,000
times the strain difference and the change of the stress residual in MPa.
The two terms are diagnostics of the exported fields. They do not isolate
a source-code change. `history.csv` treats a missing kernel log as unrecorded
only in the two known older full-load builds.

`references_50mpa.csv` extracts all ten pairs among the four strict 50 MPa
archives and the earlier installer at 50 MPa. They have the same nominal
physical inputs with different execution contexts. If a row has disjoint
intervals, a single output cannot satisfy both frozen targets at that entry.
Separate runs may still reproduce their own respective archives.

To verify one conflicting entry in each pair using only the standard library,
run the following command from the repository root.

```sh
python3 -S tests/solver/strict_witness.py "$DATA" "$MANIFEST" "$OUT/conflicts.csv"
```

This second check reads raw stress lines at steps 13 and 79, selected after
reviewing the full series. It widens the computed tolerance for each endpoint
by one floating-point increment to cover subtraction rounding and uses exact
fractions of the binary64 values for the remaining arithmetic. It requires
a positive separation for every pair. The CSV identifies one conflicting
component per pair using one-based VTK rows. It does not estimate how often
a conflict occurs in an unseen run.
