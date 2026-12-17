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

These checks do not establish performance, capacity above 16,000 degrees
of freedom, the response of a spherical cavity, or installer acceptance.
