# Comparing a fixed P0 reference with new results

Use this offline check when a change of machine could also change the historical
output. It reads complete project folders and never runs BESLE or changes the
OpenBLAS selection. It applies the existing limits to all 200 steps. The
installed Windows regression and the other acceptance checks remain separate.

## Choose the reference before evaluating the candidate

Use the strict 50 MPa box case from revision
`3342582616c78ac9d42b4309bcf4118552a743bf`. Preserve its original 18-key
`BESLE.nml`, `Mesh/Box/Transient.dat`, `Material/Data/Isotropic/Material_9.dat`,
`BESLE.log` and all 200 `Results/Results_<step>.vtk` files. Both project logs
must cover both MPI processes, identify one common kernel per project, list the
steps in order and record successful termination. The current project needs the
current template at the same load, ordered mass solves, balanced stress recovery
and its original `Results/run_parameters.txt`. For details on generating these
projects see [the strict replay procedure](STRICT_REPLAY.md).

Run from the repository root with Python 3.12 and NumPy. For example, after
extracting one verified Linux pair artifact, set PROJECT to its root and OUT to
a new directory outside both projects.

```bash
export OPENBLAS_NUM_THREADS=1
archive="$PROJECT/auto/reference"
current="$PROJECT/auto/migration/current"
mkdir "$OUT"
id=$(python3 tests/solver/frozen_p0.py pin "$archive" "$OUT/reference.json") || exit 2
printf '%s\n' "$id"
```

Record the printed SHA-256 in a trusted location with the source revision,
compiler, run and artifact identity. The pin binds the original input, data,
log, results and limits. It cannot authenticate the build on its own. Preserve
the pin, digest and archive for future comparisons. Reuse them on the next
machine instead of regenerating the historical output there.

```bash
python3 tests/solver/frozen_p0.py compare "$OUT/reference.json" "$id" \
  "$archive" "$current" "$OUT/decision.json"
```

Choose a new decision file for every comparison. The tool refuses to overwrite
existing results. It records both kernels, hashes, failing steps and positions.
It checks 5,955,000 numeric values by field and cross-checks the decision with
`tools/compare_vtk.py`. For each value the absolute error limit is
`1e-9 + 1e-6 * abs(reference)`. The relative L2 limit for the series is `1e-10`.

| Exit | Interpretation |
| --- | --- |
| 0 | The candidate passed both numerical limits against this pin. |
| 1 | The comparison completed and a numerical limit was exceeded. Read the decision file. |
| 2 | Input or verification failed. No numerical decision can be inferred. |

A change of kernel is allowed and recorded for this comparison. For a native
migration with identical dispatch, also require `same_kernel` in the decision.
A one-step project or a run of the historical inverse methods cannot serve as
the current project. Use the same approved archive for all comparisons of a
given target. A diagnostic pin never replaces the acceptance reference.

## Reproduce the paired Linux experiment

Run [53254152743](https://github.com/FelipeR1212/BESLE_v2.0/actions/runs/53254152743)
used revision `cbdfec987238a164d440564e528c29f752d29480`. Each job used two
kernels on the same host with the same binaries and projects. The job fails if
any direct migration or replay fails. Its artifact remains available for review.
Use the three original ZIPs under the names in `linux-pairs/manifest.json`.
The optional history uses the ten regular one-step ZIPs listed in
`linux-pairs/singles.json`. Place these intact archives in DATA. Use a fresh
output folder and omit the last option if only the three new archives are available.

```bash
python3 tests/solver/linux_pairs_review.py "$DATA" tests/solver/linux-pairs/manifest.json \
  "$OUT/pairs" --history tests/solver/linux-pairs/singles.json
```

A completed review records numerical failures in the tables. Its exit status
indicates whether the records could be verified. Consult `summary.json` and
`pairs.csv` for the decisions. Direct pairs use the same kernel. Crossed pairs
hold one endpoint fixed and vary the other. Replay uses the earlier algorithms.
Kernel comparisons hold the method fixed. Opposite directions reuse the same
outputs and may have different reference-dependent limits.

In `sensitivity.csv`, the first letter selects the historical run and the
second selects the current run. A is automatic and B is the alternate kernel.
One marks a component above its limit. A reference-only effect means changing
the historical endpoint can flip that decision while changing the current
endpoint alone never does. Entries that pass in all four cases are omitted.
`effects.csv` also counts locations after grouping repeated VTK rows by step,
field, vertex and component. A location can represent several rows.

When two historical component intervals are disjoint, `witnesses.csv` gives
one raw stress row per affected job. The radii are rounded outward and the
gap is computed as a rational number. A strictly positive lower bound rules
out any single value that meets both limits there. This test does not choose
the physically correct reference. `material.csv` separately checks the stored
stress against the constitutive relation evaluated from stored strain.

With the optional history, `history/previous_pairs.csv` crosses the automatic
one-step references with each current output. `history/same_kernel.csv`
compares each method across regular jobs reporting the same kernel.
`history_links.csv` checks the first-step file hashes against the new complete
runs. A byte difference alone says nothing about passing numerical limits.
