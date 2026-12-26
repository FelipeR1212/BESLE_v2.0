"""CI-only experiment on the two shear fixtures and the P2 controls.

Capture the four native solutions before any postprocessing experiments.
In two new working directories, feed constrained solutions of the captured
free system into the same field recovery. Never package this checkout.
"""
import os
from pathlib import Path
import shutil
import sys

N = 1728
FREE = "static_shear"
CASES = (FREE, FREE + "_supported", "P2A", "P2B")
GAUGES = ("mean_z", "first_z")


def prepare():
    from field_trace import prepare as trace, apply_once
    if os.environ.get("GITHUB_ACTIONS") != "true":
        raise ValueError("Requires a disposable CI checkout")
    trace()
    main = Path("BESLE_ROOT/src/BESLE.f90")
    s = apply_once(main.read_text(), "WRITE(trace_vec) b(:,1)",
                   """IF (N_total /= 1728 .OR. nreg /= 1 .OR. Steps /= 1) ERROR STOP 51
            IF (SIZE(BC_elem,1) /= 192 .OR. SIZE(BC_elem,2) /= 19) ERROR STOP 52
            WRITE(trace_vec) b(:,1), BC_elem""")
    s = apply_once(s, "WRITE(trace_vec) x_BEM(:,1)", """IF (trace_choice=='diagnostic') THEN
                WRITE(*,*) 'TEST ONLY: external vector for field recovery'
                OPEN(NEWUNIT=trace_unit,FILE='diagnostic.bin',ACCESS='stream',FORM='unformatted',STATUS='old')
                READ(trace_unit) x_BEM(:,1)
                CLOSE(trace_unit)
            END IF
            WRITE(trace_vec) x_BEM(:,1)""")
    main.write_text(s)


def matrix(data, n=N, workers=3):
    import numpy as np
    buf = np.frombuffer(data, dtype="<i8")
    pos = 3 + workers
    sizes = [int(i) for i in buf[3:pos]]
    nz = sum(sizes)
    if (len(buf) != pos+2*nz or len(sizes) != workers or min(sizes) < 1
            or tuple(buf[:3]) != (n, nz, workers) or nz > n*n):
        raise ValueError("Invalid COO layout")
    a = np.zeros((n, n))
    for size in sizes:
        ij = buf[pos:pos+size].view("<i4")
        v = buf[pos+size:pos+2*size].view("<f8")
        if ij.min() < 1 or ij.max() > n or not np.isfinite(v).all():
            raise ValueError("Invalid matrix entry")
        a[ij[:size]-1, ij[size:]-1] = v
        pos += 2*size
    if np.count_nonzero(a) != nz or not np.all(a.any(axis=0)):
        raise ValueError("Duplicate, zero or missing entries")
    return a


def gauges(a, b):
    """Border the normalized matrix with its least left singular direction.

    The last equation fixes only the displacement datum. The extra column
    absorbs a possible incompatibility. Report it even when it is nonzero.
    """
    import numpy as np
    n = len(b)
    scale = abs(a).max(axis=0)
    scaled = a/scale
    u, sv, vt = np.linalg.svd(scaled, full_matrices=False)
    z = np.zeros(n)
    z[2::3] = 1.
    pin = np.zeros(n)
    pin[2] = 1.
    norm = np.linalg.norm
    cut = sv[0]*n*np.finfo(float).eps
    if sv[-2] <= cut or abs(vt[-1] @ (z*scale))/norm(z*scale) < .9999:
        raise ValueError("Cannot isolate the expected rigid displacement")
    block = np.empty((n+1, n+1))
    block[:n, :n] = scaled
    block[:n, -1] = u[:, -1]
    block[-1, -1] = 0.
    for name, c in zip(GAUGES, (z, pin)):
        block[-1, :n] = (c/scale)/norm(c/scale)
        y = np.linalg.solve(block, np.r_[b, 0.])
        x = y[:-1]/scale
        yield name, x, dict(smallest=sv[-1], next_smallest=sv[-2], cutoff=cut,
                            multiplier=y[-1], relative_defect=norm(a@x-b)/norm(b),
                            projected_residual=norm(a@x + u[:, -1]*y[-1]-b)/norm(b),
                            datum_m=(c@x)/sum(c))


def run():
    import numpy as np
    from phase4 import ENV, exe, mpi, monitor, out, inventory, write, ROOT
    from regression import inputs, metrics
    from runtime_inventory import identity
    out.mkdir(parents=True)
    host = inventory(exe, os.name == "nt")
    host["numpy"] = np.__version__
    write(out/"host.json", host)
    shutil.copyfile("build/compile_commands.json", out/"build.json")
    report, matrices = {}, {}

    def launch(label, case, external=None, checks=None):
        folder = out/label
        for name in ("Results", "OOC", "Mesh/Box", "Material/Data/Isotropic"):
            (folder/name).mkdir(parents=True)
        f = "Material/Data/Isotropic/Material_7.dat"
        shutil.copyfile(ROOT/"BESLE_ROOT"/f, folder/f)
        inputs(folder, case, 4)
        env = ENV.copy()
        env.pop("BESLE_LOCAL_SHARED_CPU", None)
        env.update(BESLE_TEST_VARIANT="baseline", OPENBLAS_CORETYPE="Sandybridge")
        native = external is None
        if not native:
            external.astype("<f8").tofile(folder/"diagnostic.bin")
            env["BESLE_TEST_VARIANT"] = "diagnostic"
        print("Starting", label, flush=True)
        info = monitor([mpi, "-n", "4", exe], folder, env, folder, exe, 180)
        log = (folder/"BESLE.log").read_text(errors="replace")
        result = folder/"vectors.bin"
        if (info["exit"] or "timeout" in info or "Core: Sandybridge" not in log or
                ("TEST ONLY: external vector" in log) == native or
                result.stat().st_size != (8*N+192*19)*8):
            raise ValueError("Incomplete trace: "+label)
        row = dict(native=native, vectors=identity(result), config=identity(folder/"BESLE.nml"),
                   vtk=identity(folder/"Results/Results.vtk"), checks=checks,
                   fields=metrics(case, folder, 4, False))
        if native:
            mat = folder/"matrix.bin"
            row["matrix"] = identity(mat)
            row["stored_in"] = matrices.setdefault(row["matrix"]["sha256"], label)
            if row["stored_in"] != label:
                mat.unlink()
        else:
            pos = N+192*19
            data = np.fromfile(result, dtype="<f8")
            baseline = np.fromfile(out/FREE/"vectors.bin", dtype="<f8")
            if (not np.array_equal(data[:pos], baseline[:pos]) or
                    not np.array_equal(data[pos:pos+N], external) or
                    row["config"] != report[FREE]["config"]):
                raise ValueError("Changed system or recovery input")
        report[label] = row
        write(out/"report.json", report)

    for case in CASES:
        launch(case, case)
    a = matrix((out/FREE/"matrix.bin").read_bytes())
    raw = np.fromfile(out/FREE/"vectors.bin", dtype="<f8")
    bc = raw[N:N+192*19].reshape((192, 19), order="F")
    if not np.all(bc[:, 5::6] == 1):
        raise ValueError("Z is not free")
    for name, x, checks in gauges(a, raw[:N]):
        launch(name, FREE, x, checks)


if __name__ == "__main__":
    {"prepare": prepare, "run": run}[sys.argv[1]]()
