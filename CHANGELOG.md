# BESLE changelog

## Windows 2.1.1 (in development)

- Use `-O3 -fno-fast-math -ffp-contract=off` for the GNU Fortran solver.
  Reject old fast-math caches and prevent installation of the diagnostic
  binary. Compare Release with Debug, checked bounds and matched historical
  builds on both platforms. Keep direct migration differences in the reports.

### Memory and regression tests

- Check the Microsoft MPI runtime before installing application files.
  Reject a failed MPI setup with the exit code and an actionable message.
- Use one MUMPS worker for the final dense root of multi-region static
  systems. Retain distributed assembly and the requested MPI process count.
  Keep the original transient refinement policy after the two-correction
  experiment increased cross-platform differences in the large bar test.

- Let MUMPS estimate workspace per worker. Require the installed one-step
  example to finish and match the two-process output with four and eight
  MPI processes. Report memory used during factorization.
- Reuse the LU factors for fixed linear static systems only. Recompute the
  right-hand side and solve each load increment. Move dense blocks and
  sparse triplets without copying and release consumed row blocks.
- Convert the Linux verification cases to namelists and add a separate
  constrained shear test. Check a 17,280-DOF transient bar, a 2 GiB MPI
  distribution, a 50-step group ramp and the full General example separately.

### Windows test installer

- Use a distinct application ID, Start menu shortcut and project root for
  2.1.1. Refuse to install over a different BESLE build.
- Bundle the Windows user guide, dependency inventory and a SHA-256 manifest.
  Identify the test version in the solver banner, launcher and setup wizard.
- Check every installed file and run static, shear, transient and group tests
  through the generated CMD files without MSYS2 on the runtime search path.
- Wait for rank zero to flush the global MUMPS error explanation before a
  worker can terminate the MPI job. Check both singular and allocation errors.

### Input validation and output checks

- Require a configuration file and at least two active MPI ranks. Identify
  unknown keys and report failing input paths before matrix assembly.
- Read the mesh, material map and element groups once on rank zero. Check
  connectivity, region sizes, Fourier data, group IDs, types and load rows.
- Store three row indices per DRM field point. The previous assignment
  could address the rest of the triangle and failed bounds-checked builds.
- Record the effective namelist and run context in `run_parameters.txt`
  alongside results. Preserve the original transient duration in quick runs.
- Keep imposed displacements at shared geometric vertices for each Cartesian
  component. Average free components within each region for VTK visualization.
- Capture MPI diagnostics and report failed Windows runs explicitly. Check
  the parameter record and VTK output in the solver's reported directory.

### Runtime configuration

- Accept all six box faces, static load increments, element groups, regional
  material databases and non-singular integration subdivisions in BESLE.nml.
  Retain the original 18 settings and defaults. Broadcast all 29 from rank 0.
- Support the supplied static group example when transient is omitted.
  Report explicitly conflicting modes and invalid settings before assembly.
- Use the selected material database even for a single region. Update the
  single-region group load vector at each increment using the actual element
  count. Copy only the 19 defined entries for each single-region element.
- During multiregion interface detection, only rank 0 forms array sections of
  the mesh. Supply valid buffers for unused MPI arguments on worker ranks.

### Solver corrections

Ported the seven patches prepared by René Quispe Rodriguez for the Linux
2.0.1 correction set of 15 December 2026, based on BESLE 2.0 (`de44859`).
The source archive `BESLE_v2.0.1_Linux.zip` has SHA-256
`1130632ac488a8f6b202905e5059673652b7c45316176da54aeaf56b0550538f`.

- Recover shear stresses using engineering shear in the Voigt stiffness
  matrix. Tensor shear strains retain their factor of one half.
- Initialize single-region surfaces outside the bounding-box faces as
  traction free when element groups are not used.
- Stop on a negative MUMPS global status during initialization, solution or
  cleanup. Report the failing job and diagnostic codes before aborting MPI.
- Send 64-bit local nonzero counts and transfer matrix entries in blocks
  of at most 2^26 values. Receive contiguous column blocks in Distr_mat2
  using the correct MPI element type and count.
- Interpret an analysis with both mode flags cleared as static. Default
  to one static step when necessary and print a note. Ignore the Windows
  template's inactive transient step count for static VTK file naming.
- Use MPI_DOUBLE_PRECISION for double-precision timing reductions and
  broadcasts in the Fortran sources.
- Warn when a single-region mesh has nonpositive signed volume. Check the
  surface normals before interpreting results.

The Windows runtime configuration, optional one-step verification, MPI
status array and contributor credits are preserved. The installer version
will be updated during packaging. This entry does not certify large MS-MPI
runs or eight-process operation. Adaptive near-singular integration for
thin structures remains outside this correction set.
