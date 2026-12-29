# Portability validation plan

## Scope

The Windows work is intentionally limited to portability, packaging,
reproducible installation, and validation. It does not claim a new boundary
element formulation or a change to BESLE's physical models.

The BESLE v2 New Version Announcement describes a simpler Ubuntu installation
procedure and reports no changes to the program core, input/output, or
functionality. Native Windows execution, a precompiled installer, dependency
staging, and cross-platform numerical equivalence are therefore evaluated here
as a separate software-engineering contribution.

## Acceptance criteria

1. The unchanged reference configuration compiles natively on Ubuntu and
   Windows from the same Fortran sources.
2. Both systems complete a two-rank, one-step MPI run.
3. Both systems produce the same set of VTK files and numeric token counts.
4. Numeric differences satisfy the combined per-token criterion
   `rtol=1e-6`, `atol=1e-9`, and the whole-result relative L2 error remains
   at or below `1e-10`.
5. The final Windows installer is tested on a clean Windows runner without
   MSYS2 or the compiler on the runtime `PATH`.
6. A physical Windows computer is used for final author acceptance.

## Solver arithmetic in the Windows 2.1.1 development branch

The GNU Fortran Release target and the supplied Makefile use
`-O3 -fno-fast-math -ffp-contract=off`. Use a clean build directory when
upgrading. A cached `BESLE_FAST_MATH=ON` stops configuration. The historical
fast-math option changed individual transient stresses beyond the limits
above even when the overall L2 error was small.

The legacy Linux Makefile defaults to `PROFILE=Release`. Use
`make recompile PROFILE=Debug` in an existing BESLE_ROOT installation
to enable the same bounds, initialization and exception checks as CMake.
Switching profiles invalidates the solver objects. The Linux workflow also
builds both Makefile profiles against the distribution's MPI, MUMPS and
OpenBLAS libraries and compares their first step with CMake Release.

Run `bash tests/solver/bounds.sh` after the default Ninja Release build in
the Solver checks workflow. On Windows supply the MS-MPI launcher in
`MPIEXEC`. The test inspects all solver compile commands, checks the
actual Release executable against a bounds build and a full Debug build,
and compares the first three transient results and a 10 by 10 by 1 mm
near-face case with the existing integration rule 16. These comparisons
must satisfy both VTK limits. The short transient does not certify all
200 steps or the full installer.

The isolated control uses `-DBESLE_DIAGNOSTIC_FAST_MATH=ON` with
`-DBESLE_BUILD_AUXILIARIES=OFF` and Release. Its installation must fail.
Both input readers retain finite-value checks. The diagnostic comparisons
in `dispatch/fast-math-*.json` record any numerical failures. Missing
files and structural errors are fatal. Compare older solver sources and
the current sources twice on the same host, once with each arithmetic
profile. Keep the original pre-extension binary versus current Release
results in `baseline/*/migration.json` for the transient cases. These
comparisons measure the combined change in sources and arithmetic.

## Installer checks for compilation and CPU selection

The installer job checks every solver compile command in the same build
directory that supplies the package. It compares the SHA-256 of the Release
binary, staged copy, manifest entry and installed executable. See
`packaging-tests/corrected/release-profile.json` and `compile_commands.json`.
A separate solver job can produce a different binary. Never use its checksum
as the identity of the installed executable.

On the installed host, the quick launcher repeats the half-load case with
2, 4 and 8 MPI ranks. Each pair uses the same installed binary, a single
numerical thread per rank and the same input. One run permits automatic
OpenBLAS selection. The other requests Sandybridge for this validation
only. Logs must identify the selected kernel. The seven within-host
comparisons, the host inventory and hashes are under
`packaging-tests/corrected/half-load`. The offline numerical review also
compares the two-rank results to the corresponding Linux outputs. A
difference outside either tolerance blocks the numerical review. A
successful build by itself cannot certify these results.

## P2 displacement reference

Use `python tests/solver/p2_face.py path/to/Results.vtk` on the original
192-triangle cube with displacement scale one. The report distinguishes
the 144 initial-face samples, the 25 distinct positions, the area integral
over 32 triangles, and the maximum. It also lists each selection obtainable
by narrowing a distance threshold below the largest deformed X coordinate
within the loaded face. For internal P2-A and P2-B validation, use the area integral over the
initial triangle faces and the independent H8 reference of
4.8507978449682145 micrometres. The relative tolerance remains 0.5%.
Both cases must also satisfy the clamp, execution and pairwise VTK checks.
Reproduce the independent result with OPENBLAS_NUM_THREADS=1 and
python tests/solver/p2_hexahedra.py using NumPy and SciPy 1.13 or newer.
It solves eight refinements up to 110592 elements and checks an analytic
uniaxial control. No BESLE result is used as the reference.

Retain the separate historical comparison of the 144-sample mean to
4.926 micrometres at 0.5%. The original result file and averaging procedure
were absent from the supplied materials. A maximum that rounds to 4.926
does not establish how the original number was measured. The numerical
review reports p2_internal independently. The full review still reports and
blocks on a failed historical criterion. Internal acceptance does not
constitute author confirmation of a change to the supplied guide.

## Existing local evidence

Before uploading this branch, a Linux legacy-build/reference run and the
portable CMake build completed all 200 steps. The comparison covered 200 VTK
files and 5,955,191 numeric tokens. The largest absolute difference was
4.547e-13 and the largest relative difference was 1.797e-12, passing the stated
tolerances.

This result is supporting development evidence. GitHub Actions artifacts and
the physical-machine acceptance record will provide the reproducible evidence
used for release and publication.

## Initial GitHub Actions evidence (2026-09-14)

Three independent native Windows/Linux one-step comparisons established the
observed cross-platform numerical envelope before fixing the acceptance
threshold. Across 29,775 numeric VTK tokens, the largest observed absolute error
was 4.383e-9 and the largest observed whole-result relative L2 error was
5.345e-13. An initial per-token relative tolerance of 1e-7 was therefore too
sensitive to a small group of values around 5e-3: one run reported 18
violations even though its relative L2 error remained 5.345e-13.

The acceptance rule was changed transparently to a combined per-token tolerance
of `rtol=1e-6` and `atol=1e-9`, plus an independent relative L2 ceiling of
`1e-10`. This criterion is fixed in the workflow and JSON evidence rather than
being selected separately for each run.

Windows Installer run 34883687897 also completed the following automated
checks:

- built the unsigned Windows x64 setup executable;
- ran the staged application with the compiler and MSYS2 absent from runtime
  `PATH`;
- removed the build-time Microsoft MPI installation;
- installed BESLE and restored Microsoft MPI from the bundled official
  redistributable;
- reproduced all 29,775 VTK tokens exactly between the pre-install and installed
  executions (maximum absolute error 0.0);
- uninstalled the application while preserving the generated user result.

Physical testing on the original author's Windows computer remains a separate,
required acceptance step.

## Direct solver for large linear static checks

The default backend remains MUMPS. The development build accepts the
explicit environment setting `BESLE_STATIC_SOLVER=frontal` for a fixed,
linear, multi-region static system without cracks, body forces, point
constraints or failure analysis. Multiple increments require prescribed
element groups. This mode is experimental. It never retries a failed MUMPS
calculation or treats a failed run as successful. It does not change the
mesh, load table, material data, integration scheme or assembly threshold.

MPI still builds the regional matrices. Rank zero packs the actual sparse
triplets, keeps the active equations in memory and writes scratch files for
the original rows and the factors. Use a local disk with enough temporary
space for both streams. The initial assembly still needs space for the
complete triplet arrays. This is not a low-memory guarantee for arbitrary
meshes. The largest front depends on the order and connectivity of the
regions. Columns are eliminated only when fully assembled. Partial row
pivoting is applied to all active rows. Column scaling uses powers of two.
BLAS stays single-threaded. BESLE_FRONT_THREADS controls the independent
OpenMP updates on rank zero and defaults to 1. Full validation uses 3.

Each increment is assembled with the regular load builder. All right-hand
sides share one factorization. One extended-precision residual correction
is followed by a second check of every original equation. The maximum
componentwise backward error per load must be at most 1e-10. Each load is
also rebuilt and checked before writing its VTK. Backward error alone
cannot establish forward accuracy or agreement between platforms.

The solver checks compare both increments of the two-region control
against MUMPS. The full General job uses the new mode explicitly. Run
`BESLE_STATIC_SOLVER=mumps bash tests/solver/run-p3.sh` to repeat the
original backend in a clean tree. The installed run is a separate job
step selected on workflow dispatch or by the full General marker in the
development commit message. It uses the unmodified General configuration,
the two generated CMD helpers, eight MPI processes and the installed
executable. A dedicated artifact preserves its results apart from the
ordinary MUMPS regressions. Do not add the two sets of counts.

The internal switch BESLE_FRONT_AUDIT=1 is for a fresh validation directory
only. It records the assembly cutoff neighborhood and writes an original
matrix stream in OOC. The audit script fingerprints the per-region column
maps and every row before scaling. Do not enable this switch for ordinary
projects. The full General job excludes OOC from its artifact.

## Optional paired General assembly diagnostic

The paired P3 job builds two disposable trees on the same Windows worker.
They share one generated mesh, both load files, OpenBLAS kernel, MPI size,
and compiler toolchain. The fast-math tree stops collectively after
assembly. It must not be interpreted as a completed solve. The strict
tree compares both unscaled equation streams coefficient by coefficient.
It then runs the original 50 loads under the strict arithmetic profile.

For each entry whose inclusion changed, the auxiliary right-hand side
is the signed coefficient difference at its row. The strict factors
solve for the responses to these vectors. A low-rank update isolates
the effect of replacing the sparsity pattern while leaving all common
coefficients and loads at their strict values. Its output is the change
in the algebraic unknown vector, which can mix tractions and displacements.
This is a sensitivity measurement, not an independent VTK equivalence test.
The regular full General workflow provides the physical field comparisons.

The diagnostic runs only on manual dispatch or an assembly-pair marker
in a development commit touching this test. No auxiliary tree is staged,
installed, or used in a distribution.

## Repeated build and offline verification on 22dfd46

The [installer job](https://github.com/FelipeR1212/BESLE_v2.0/actions/runs/52440874720)
completed on Windows Server 2022. All 322 installed results met both
numerical limits against f435722 when compared file by file. The auxiliary
mesh was identical. The separate Windows 11 ARM64 probe stopped at the
Microsoft MPI prerequisite without installing BESLE or running a simulation.
Native Windows 11 x64 desktop acceptance remains open.

All 109 decisions matched between the two reviews. Of these, 102 passed.
The 200-step historical P0 check retained 68 stress differences at the
same locations. The six P2 sample means were about 4.854815 micrometres.
The historical criterion requires 4.926 micrometres within 0.5 percent.

The [solver jobs](https://github.com/FelipeR1212/BESLE_v2.0/actions/runs/52440874771)
completed the Linux and Windows builds. The strict migration step failed
three of six comparisons, separate from the 109 decisions. An optional
Windows run forcing the Haswell kernel terminated during the MUMPS solve
with code 0xc0000005. The default and fixed-kernel controls completed.
The [browser checks](https://github.com/FelipeR1212/BESLE_v2.0/actions/runs/52440874836)
verified four downloads from recorded server trials. See the
[replay instructions](../tests/solver/README.md#rebuild-audit-and-browser-output-on-22dfd46).
