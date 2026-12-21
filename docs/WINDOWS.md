# Windows support (development branch)

This branch packages the 2.0.1 solver corrections and the extended namelist
in BESLE for Windows 2.1.1. See the [configuration guide](RUNTIME_CONFIGURATION.md)
for input examples and compatibility with earlier projects.

## Current status

The code is compiled with GNU Fortran in the MSYS2 UCRT64 environment and uses
Microsoft MPI plus the MSYS2 parallel MUMPS package. GitHub Actions builds and
runs the same one-step reference case on Ubuntu and Windows, then compares every
numeric token in the generated VTK files.

This is development documentation. The Windows Installer workflow now produces
an unsigned setup executable and validates its complete install/run/uninstall
cycle. It remains a development artifact until physical Windows acceptance is
recorded.

## Developer build

Required Windows build components:

- MSYS2 UCRT64
- GNU Fortran
- CMake and Ninja
- Microsoft MPI runtime and SDK bindings
- parallel MUMPS package

From an MSYS2 UCRT64 terminal:

    pacman -S --needed \
      mingw-w64-ucrt-x86_64-cmake \
      mingw-w64-ucrt-x86_64-gcc-fortran \
      mingw-w64-ucrt-x86_64-msmpi \
      mingw-w64-ucrt-x86_64-mumps \
      mingw-w64-ucrt-x86_64-ninja \
      mingw-w64-ucrt-x86_64-pkgconf

    cmake -S . -B build -G Ninja \
      -DCMAKE_BUILD_TYPE=Release \
      -DCMAKE_Fortran_COMPILER=/ucrt64/bin/mpifort.exe \
      -DCMAKE_PREFIX_PATH=/ucrt64

    cmake --build build

The executable must be launched with its working directory set to the simulation
project, because its input configuration uses relative paths. Parameters are now
read from the external `BESLE.nml` file; see the
[runtime configuration guide](RUNTIME_CONFIGURATION.md).

## Runtime parameters in the 2.1.1 development build

The [template](../BESLE_ROOT/BESLE.nml) contains 29 settings. Existing
18-setting files work without editing. The new names require a rebuilt solver.
To switch to a constant static load, change the corresponding entries together.

```fortran
    transient = 0
    quasi_static = 1
    static_steps = 1
    load_profile = 'Heaviside'
```

- With `quasi_static = 1`, an omitted `transient` defaults to zero. Explicitly
  enabling both modes is an error. Use `ramp` for linear increments.
- Faces 1 through 6 correspond to Y min, X max, Y max, X min, Z min and Z max.
  Enter a value and type per axis in XYZ order. Use 0 for displacement (m)
  or 1 for traction (Pa). Set the second entry to -1 to disable a face.
  Faces 2 and 4 retain their legacy loads and constraints when omitted.
- Positive `bc_groups` selects `BCs_1.dat` through `BCs_N.dat` in
  `fileplace_BCs`. These files override every face and supply the load history.
- Positive `n_materials` selects the subdirectory `material_coefficients_database`
  under `fileplace_material`. Each region in `List_Mat.dat` references one
  `Mat_<id>.dat`. A single coefficient file is used when `n_materials = 0`.
- Set `int_type` to 1, 4, 8 or 16 for non-singular integration. The default is 4.

See the [test cases](../tests/solver/README.md) for input paths and scope.

## Validation-only step limit

`BESLE_MAX_STEPS=1` shortens the published 200-step reference problem for CI.
When the variable is absent, the active mode uses `time_steps` or `static_steps`.
Both the launcher and the executable require a readable configuration file.
The solver reads `BESLE_CONFIG_FILE` when set, otherwise `BESLE.nml` in its
working directory. An input error identifies the parameter or file and
returns a nonzero MPI status before matrix assembly. A nonempty
`BESLE_MAX_STEPS` must be a positive integer.

The solver echoes the 29 effective settings and writes `run_parameters.txt`
in the output directory before solving. Check the final process status and
VTK files for completion. The record includes the active MPI size, compiler,
planned steps and requested OpenBLAS kernel. Automatic dispatch is CPU dependent.
Copy the recorded namelist into a new project with the same input data to
replay it. Reapply the MPI size and any external step limit separately.
The original step count controls file numbering and the transient duration.

For the standard project layout, the launcher archives the previous `Results`
folder, `OOC`, `BESLE-used.nml` and `BESLE.log` in `history`. Create a custom
`fileplace_results` before running and back it up yourself. The launcher checks
the solver's reported directory and never moves an arbitrary custom folder.

### MPI failures and memory

Check the final exit code and the log. A completed setup stage can precede
a failed solve. `INFOG(1) = -10` indicates a numerically singular matrix.
Review constraints and possible rigid-body motion. For `-13`, check available
memory and try two MPI processes or a smaller mesh. Raising the process count
can increase total memory demand. With `Working_memory = 0`, MUMPS sizes its
workspace from the matrix analysis. The previous setting of 13 requested
a ceiling of 13,312 MB **per worker** even for small models. A positive
compile-time setting still selects `1024 * Working_memory` MB per worker.
The log records `ICNTL(23)` and memory statistics from MUMPS. BESLE's own
arrays also consume RAM. For workspace errors such as `-9` or `-19` review
the workspace margin and available memory. With automatic workspace sizing,
  static interface models with at most 8,192 unknowns use in-memory factors.
  This threshold limits a dense input matrix to 512 MiB, not total memory.
  Outside this and the shared-CPU case below, the configured
  `Out_of_core` value applies (default 1). Check
  `MUMPS out-of-core (ICNTL(22))` in the log for the effective mode.
Provide disk space in the project for out-of-core data.

On static interfaces with at most 8,192 unknowns and more than three
MUMPS workers, this development build requests an unsplit last front
with `ICNTL(13) = number of workers`. The distributed input and MPI world
size are unchanged. The log records the threshold. The large General
model retains its previous settings.

On linear static models the solver retains the LU factors while changing
the load vector at each increment. This reduces repeated work. The first
factorization still needs enough memory for the full system. For example,
the General model has 77,760 degrees of freedom and about 788 million
nonzero entries. The triplets alone take about 12.6 GB, before the
factorization workspace. Do not infer capacity for this model from the
one-step test on the small bar.

## Installer behavior

The installer workflow compares eight numerical packages, including the
Fortran compiler, with `packaging/windows/toolchain.lock` before building.
If MSYS2 updates those packages, review the differences and revalidate a
lock update on the development branch. The lock checks the installed versions.
It does not archive an MSYS2 mirror. The standalone solver workflow remains
independent so it can expose compatibility changes in newer compilers.

The unsigned installer is built automatically after the native build succeeds.
The test build uses a separate application ID, a versioned Start menu entry
and an optional desktop shortcut. Keep the default `Program Files\BESLE\2.1.1`
directory. Existing 2.1.0 project shortcuts still launch the earlier version.
To try existing inputs, create a new project and copy the input data and
namelists. Keep the newly generated CMD files. The installed `VERSION` and
`BUNDLED-FILES.sha256` files identify the build and its payload.
If Microsoft MPI is missing, the verified Microsoft redistributable is installed
silently.

Installation and the BESLE runtime interface are English-only. The installer
bundles only English messages, disables language selection and does not reuse
an earlier installation's language. Menus, configuration errors, auxiliary
launchers and editable NML instructions use English; generated CMD helpers
suppress Windows' localized pause prompt and display their own English prompt.
Windows-owned UI, such as SmartScreen, is controlled by the operating system.
Existing user projects are preserved rather than having their comments rewritten.

The launcher deliberately offers only two choices: an optional one-step test to
verify the installation, or creating a simulation folder without running any
calculation. In both cases BESLE creates a separate project under
`Documents\BESLE\2.1.1\runs`, including its editable `BESLE.nml` and the
`run-this-simulation.cmd` execution helper. The create-only choice does not
start MPI and does not generate a log, used-configuration copy, or VTK result.
Editing `BESLE.nml` directly and launching
`run-this-simulation.cmd` runs that project without recompilation. Previous
results are archived under `history`, and uninstalling BESLE does not remove
these user projects.

Two additional CMDs select explicit profiles on AVX-capable Windows x64
systems. They set options only in the child process. Windows must confirm
AVX support before the launcher archives an earlier run.

- Use `run-reproducible.cmd` for MUMPS with the Sandybridge OpenBLAS kernel.
  For linear transients with failure disabled, this also solves the local
  stress and gradient equations with a scaled, pivoted LAPACK solve for
  all three nodes. It preserves the original equations and output units.
  Static cases and failure analyses keep the original stress calculation.
  To compare the same transient on Linux use one BLAS thread, the same
  MPI count, `OPENBLAS_CORETYPE=Sandybridge` on an AVX-capable x64 CPU
  with `BESLE_STRESS_RECOVERY=balanced` and `BESLE_DRM_MASS=solve`.
  On eligible multi-region transients this profile solves the regional
  mass equation `M F = G That - H Uhat` with pivoted LU and a transposed
  solve on rank zero. The two products on the right are accumulated in
  increasing inner-index order with contraction disabled. This avoids
  CPU-dependent reduction order in the compiler's MATMUL implementation.
  It can cost more than the default path. Differences in assembly, BLAS or
  MPI may still cause roundoff. Compare all fields with the specified
  tolerances. The global MUMPS solver remains unchanged. This
  option requires no failure, crack or body forces and automatic memory
  management. Regions above 2,048 unknowns retain the distributed inverse.
  The cap bounds one additional transpose to 32 MiB. Check the number of
  regions using direct solves in `drm_mass_solves` in the profile.
  The ordinary Windows helper clears `BESLE_DRM_MASS` and uses the
  legacy inverse by default. To reproduce an older project, check that
  `BESLE_STRESS_RECOVERY` is unset or set to `legacy`.
- Use `run-static-front.cmd` for experimental frontal LU with the same kernel
  and three threads for dense fronts. MPI assembles the system. Rank zero
  factors it once and verifies each right-hand side. Use only fixed linear
  multi-region statics without cracks, failure, body forces or point
  constraints. Multiple steps require prescribed element groups. For the
  original General model, run `Mesh\General\run-general.cmd` first, then use
  the P3 namelist in `tests/solver/config/P3.nml` from the matching source
  tree. Allow about 21 GB just for the two scratch files, plus space for
  the run and sufficient memory for assembly and factorization.

The ordinary helper retains the existing environment and defaults to MUMPS
and automatic OpenBLAS dispatch. There is no automatic solver retry. The
launcher records the selected profile, observed kernels, stress recovery method, process count and
file hashes in `numerical-profile.json` beside the VTK files. Check this record
and `BESLE.log` when comparing machines. Only a bundled DLL is hashed.
For an uninstalled developer build using a DLL from the toolchain, the
DLL hash is null. A fixed kernel does not guarantee
identical results for every problem or CPU.

The same `BESLE.nml` also selects the MPI process count with `mpi_processes = 2`
(the default), `4`, `8`, or another integer of at least two. Missing values in
older projects default to two. The launcher validates this field before
archiving outputs or starting MPI, then passes it to `mpiexec -n`. Numerical
libraries remain limited to one thread per process. The actual MPI count is
recorded in `BESLE.log`; the two-choice menu is unchanged. For manual Linux or
Windows commands, MPI's command-line count remains authoritative.

With more than four ranks, small multi-region static systems with at
most 8192 unknowns request SCOTCH ordering and an unsplit final root.
The MUMPS log reports which ordering actually ran. For reproducible
linear transients with more ranks than local CPUs and
more than four ranks, the Windows launcher permits a single MUMPS block
when the input occupies at least one eighth of the dense pattern, the
memory limit is automatic and a dense double-precision factor fits in
256 MiB. This bound excludes other work arrays and copies. The factor is
held in memory and processed by one worker. Assembly and matrix transfers
remain distributed. With a fixed time step, multiple regions, face loads,
no cracks, no failure and no body forces, this path retains the same LU
factorization for subsequent right-hand sides. Each step still updates
the prescribed load and displacement history and solves the system.
Check `transient_single_block` and `transient_reuses` in the profile.
For a 200-step run that qualifies, expect one initialization and 199
reuses. Avoid requesting more processes than logical CPUs for speed.

The Windows installer tests require two, four and eight processes for the
one-step example. They check the actual rank count and compare every VTK
value. An allocation failure, including MUMPS error `-13`, fails acceptance.
The launcher does not silently fall back to fewer ranks.
Linux tests validate two, four and eight processes. Other counts/cases depend
on the user's machine and require their own validation.

The same project also contains runtime-editable auxiliary configurations:

- `Material\Material.nml` with `run-material.cmd`;
- `Mesh\General\General.nml` with `run-general.cmd`;
- `Mesh\Polycrystal\Polycrystal.nml` with `run-polycrystal.cmd`.

In each pair, the `.nml` file is the editable configuration and the `.cmd`
file only launches the installed generator. The installer includes the four
required native auxiliary executables and their Voro++ and Triangle runtime
components. Auxiliary outputs, logs, used-configuration copies, and archived
results remain inside the user project and survive uninstall. See the
[runtime configuration guide](RUNTIME_CONFIGURATION.md) for the parameter
scope and limitations.

Because the installer is intentionally unsigned, Windows SmartScreen may display
a warning. The release will include a SHA-256 file so users can verify the exact
download before running it.


## Numerical verification on Windows

Use the matching revision of `tests/solver/Validate-BESLE.ps1` with a
64-bit PowerShell process. Supply the full installed commit through
`-ExpectedCommit` or an adjacent `BUILD_COMMIT.txt`. Add
`-RequireWindows11X64` to reject Windows Server, ARM64 and 32-bit shells
before the first simulation. The result records the machine type, the
installed MS-MPI and OpenBLAS file identities, each observed kernel and the
output file hashes. A passing result covers the quick and cube checks only.
The interactive installation, project editing, history and preservation
after uninstall require separate observations on the target desktop.

The optional CI test `tests/solver/installed_matrix.py` runs only on a
dedicated Windows test machine. It records the DLLs mapped by live solver
processes as well as the installed file hashes. The P0 check uses all 200
increments of the half-load project. A repeatable BLAS kernel alone does
not guarantee identical transient fields across different builds.
