# Automatic OpenBLAS selection in BESLE 2.1.1 for Windows

## Use in a project

Copy [run-automatic.cmd](../../tools/run-automatic.cmd) next to the original
`run-this-simulation.cmd` and `BESLE.nml` in a trusted project. Close any
previous run in that directory. Double-click the new file to start the full
configured simulation from the beginning. The installed launcher archives
earlier output, including incomplete output, under `history`.

The optional script clears any inherited `OPENBLAS_CORETYPE` in its local
environment, invokes the original Standard launcher and returns its exit code.
It has no retry loop and makes no persistent environment changes. Check
`Results/run_parameters.txt`, `BESLE.log` and, on success,
`Results/numerical-profile.json` for the effective configuration. If a study
requires a specific kernel, follow its protocol. Automatic selection may
still choose Haswell on other hardware.

## Observed behavior

All four experiments used the same installer from revision `10f88fb`. The
native runs used Windows Server 2022 x64, P0 at 100 MPa and two MPI ranks.
Hardware allocations can repeat. The counts describe the recorded jobs.

* [Paired launches](https://github.com/FelipeR1212/BESLE_v2.0/actions/runs/52660034514)
  produced 43 valid first steps in 48 launches. In the 9V74 job, all five
  assignments with Haswell on rank 1 stopped during the MUMPS call. The other
  seven completed, including Haswell on rank 0 with Sandybridge on rank 1.
  The two kernel lines can arrive in either order. The analysis checks the
  rank 0 setting and both observed kernel names. Module hashes and matching
  scratch file prefixes identify a repeated observation. They cannot identify
  the failing instruction or assign fault to a particular DLL.
* [Configured launches](https://github.com/FelipeR1212/BESLE_v2.0/actions/runs/52660701103)
  supplied four full triplets. The
  [first EPYC survey](https://github.com/FelipeR1212/BESLE_v2.0/actions/runs/52661975389)
  supplied one. Its worker 3 stopped after the inherited Quick failure
  `0xc0000409`, before exercising the helper. Its launcher exit was never
  recorded. The [follow-up](https://github.com/FelipeR1212/BESLE_v2.0/actions/runs/52662287054)
  recorded exits before validation and supplied three more triplets.
  Eleven of the sixteen survey jobs did not match the CPU selection.
* In four completed triplets on 9V45 or 9V74, the inherited Quick attempt
  failed and the next configured automatic run finished all 200 steps.
  In all eight triplets the automatic and clean Standard VTK files matched
  byte for byte, 1,600 pairs in total. The native checks also verified snapshots
  of the preceding output under `history` before each transition.
* The [native controls](https://github.com/FelipeR1212/BESLE_v2.0/actions/runs/52640910971)
  use the **current** numerical method in the 100 MPa case named `legacy`.
  The Linux and Windows controls use Sandybridge. The review checks effective
  namelists, material, mesh, method, hashes and 200 steps. Its 132 comparisons
  comprise 16 within jobs, 84 between jobs and 32 against the native controls.
  All passed the existing numerical limits. These comparisons reuse outputs.
  The 50 MPa historical migration, the 109 numerical decisions and Windows
  11 x64 desktop validation remain separate.

## Recheck saved runs

Use Python with NumPy from the repository root. Place each original ZIP in
`data` under its recorded `<artifact-id>-<name>.zip` name. The manifests in
`tests/solver/windows-dispatch` identify the individual jobs. The installer
is pinned in `dispatch_review.py` and the two native series in
`automatic_review.py`. The offline review reads these packages as data.

```sh
p=tests/solver/windows-dispatch
python3 tests/solver/dispatch_review.py data "$p/manifest.json" out/ranks --history "$p/earlier.json"
python3 tests/solver/automatic_review.py data "$p/automatic.json" out/configured --epyc "$p/epyc.json" --followup "$p/followup.json"
python3 -m unittest discover -s tests/solver
```

Use fresh output directories. Omitting `--history` limits the first command
to the paired rank experiment. Omitting both survey arguments limits the
second to the initial four triplets. A successful audit confirms that the
archives were interpreted consistently. Read the status columns for individual
outcomes, including failed diagnostics and missing results. In `runs.csv`,
`code` is the launcher exit where available. In the paired rank experiment
the exit is from the MPI launcher. The original Quick interruption retains
the process signal with an empty launcher exit. The CPU survey lists every
allocation, including those that never ran the numerical test.
