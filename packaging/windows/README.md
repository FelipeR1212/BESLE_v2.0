# BESLE 2.1.1 for Windows x64

This test package targets native x64. On Windows 11 ARM64 the bundled
Microsoft MPI installer failed to provide mpiexec.exe. Setup now checks this
prerequisite before copying BESLE. A successful x64 installation on Windows
Server does not establish native Windows 11 desktop compatibility.

**Unsigned test build.** This version includes the BESLE 2.0.1 solver fixes.
Use it for verification. The mean loaded-face displacement in the clamped
cube benchmark is still under review. The full 57-region example needs
further validation.

## Start a project

1. Extract the ZIP. Compare the SHA-256 of the setup program with the
   supplied checksum. In PowerShell, run
   `Get-FileHash .\BESLE-2.1.1-Windows-x64-Setup.exe -Algorithm SHA256`.
   Check the published build record as well. A checksum alone does not
   authenticate the publisher.
2. Run the setup program with administrator approval. Keep the default
   `Program Files\BESLE\2.1.1` folder. Setup installs Microsoft MPI if absent.
3. Open **BESLE 2.1.1** from Start or run `run-besle.cmd` from the installation.
   Choose **1** (Quick) for a one-step check or **2** (Create) to prepare a
   project without starting a calculation. Both display the new folder under
   `Documents\BESLE\2.1.1\runs`.
4. Edit the project's `BESLE.nml` with a plain text editor. Keep the
   `&BESLE_CONFIG` line and final `/`. Save as plain ASCII or UTF-8 without BOM.
   Double-click `run-this-simulation.cmd` (Configured). The shipped transient
   case runs **200 steps** in this mode. Quick only limits the verification run.
5. Check the completion message and `BESLE.log`. Open the VTK files under
   `Results` in a compatible viewer. Keep `BESLE-used.nml`, the input data and
   `Results\run_parameters.txt` with the results. The parameter record is
   written before the solve and cannot establish success by itself.

The next run moves the previous standard results and log into `history`.
Back up custom output folders yourself. To reuse earlier work, create a new
2.1.1 project and copy the inputs and namelists into it. Keep its new CMD
files. Earlier shortcuts still point to the earlier installation.

## The 29 BESLE.nml settings

| Settings | Meaning |
|---|---|
| `mpi_processes` | Start with 2 MPI processes, one numerical thread per process. |
| `mesh_file`, `fileplace_mesh`, `scale_size_1` | Mesh name without .dat, directory and conversion factor for geometry. |
| `material_coefficients_file`, `fileplace_material`, `scale_prop_mat` | Material name without .dat, directory and conversion factor for properties. |
| `n_materials`, `material_coefficients_database` | Use 0 for a single file. A positive value selects a regional map with List_Mat.dat and Mat_ID.dat. |
| `int_type` | Non-singular integration subdivisions per triangle. Choose 1, 4, 8 or 16. |
| `transient`, `quasi_static`, `static_steps` | Choose one active mode. Use 0, 1 and 1 respectively for a single static step. |
| `time_steps`, `dt`, `density` | Positive step count, time interval and density for transient analysis. |
| `load_profile`, `omega`, `phase` | Choose 'Heaviside' for a constant load or 'harmonic' with angular frequency and phase. |
| `bc_groups`, `fileplace_BCs` | Positive counts select BCs_1.dat through BCs_N.dat in this directory. Groups override face settings. |
| `box_face_1`, `box_face_2`, `box_face_3` | Y minimum, X maximum and Y maximum. |
| `box_face_4`, `box_face_5`, `box_face_6` | X minimum, Z minimum and Z maximum. |
| `results_file`, `fileplace_results` | Output base name and folder. Create custom folders before use. |

For each active face, supply three value/type pairs in X, Y, Z order.
Type 0 imposes displacement in metres. Type 1 applies traction in pascals.
Six zeros fix the face. Use `6*-1.d0` to disable the face. Paths are relative
to the project. Forward slashes work on Windows.

## Generate inputs

Edit the namelist and run the corresponding command in the project folder.

| Folder | Edit | Run |
|---|---|---|
| `Material` | `Material.nml` | `run-material.cmd` |
| `Mesh\General` | `General.nml` | `run-general.cmd` |
| `Mesh\Polycrystal` | `Polycrystal.nml` | `run-polycrystal.cmd` |

Check that the main namelist points to the generated data. For the 57-region
example, run General with its original settings before using the group files.
Its matrix has about 788 million nonzero entries. The triplets alone need
about 12.6 GB. The full solve requires considerably more memory. A
successful Quick test cannot determine capacity for this model.

## Limits and diagnostics

- **Memory.** More MPI processes can require more total memory. MUMPS error
  -13 indicates an allocation failure. Try two processes or a smaller mesh.
  Check disk space for out-of-core files. MUMPS sizes its workspace
  automatically. With that setting, static interface models of up to 8,192
  unknowns use in-memory factors. This does not bound total memory use.
  Other cases retain the configured Out_of_core setting. Check ICNTL(22)
  in the log. Working_memory and Out_of_core are compile-time options.
- **Constraints.** For MUMPS error -10 check for rigid-body motion and
  missing constraints. After an error, inspect the log before rerunning.
- **Thin plates.** This build does not include the proposed near-singular
  integration changes. As a starting point, use `int_type = 16` and elements
  no longer than about four times the thickness. Check mesh convergence.
- **Build record.** VERSION identifies the build. BUILD-PACKAGES.txt lists
  the build environment, third-party-licenses/MSYS2-RUNTIME-PACKAGES.tsv
  records runtime DLL versions and BUNDLED-FILES.sha256 covers the payload.
  This package uses GNU Fortran 16.2.0, MUMPS 5.9.2, ScaLAPACK 2.2.3,
  OpenBLAS 0.3.34, Scotch 7.0.18, METIS 5.1.0, ParMETIS 4.0.3 and the
  MSYS2 bindings for Microsoft MPI 10.1.1. An existing MPI runtime can differ.
  The INSTALL file describes the original Linux source installation.

Remove the 2.1.1 test build from Windows Installed apps. Projects under
Documents remain in place. Microsoft MPI is a shared component.
