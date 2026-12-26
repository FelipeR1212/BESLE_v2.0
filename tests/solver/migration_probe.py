"""One-step diagnostic on disposable CI builds. Never install the probe binary.

Keep the original and ordered DRM mass paths separate. For each one record
the actual element equations, the old inverse solution, and recover_balanced
on the same right hand sides. Also run the pristine solver for both endpoints.
"""
import os
from pathlib import Path
import re
import shutil
import sys

from recovery_probe import patch

F90 = Path("BESLE_ROOT/src/Response_S_S.f90")
MESH = "Mesh/Box/Transient.dat"
MATERIAL = "Material/Data/Isotropic/Material_9.dat"


def instrument(original):
    source = patch(original)
    # Use the implementation in this very build instead of restating the
    # scaling algorithm from the older inverse-versus-DGESV experiment.
    i = source.index("    ! The first six unknowns have stress units.")
    j = source.index("    ! Save enough to reconstruct each element system", i)
    return source[:i] + """    balanced=original
    rhs3=raw
    CALL recover_balanced(balanced,rhs3,el)
""" + source[j:]


def run():
    from phase4 import ENV, ROOT, WIN, exe, mpi, monitor, out, write
    from runtime_inventory import identity, inventory
    from installed_dispatch import half_input

    trial = ROOT / "trial" / exe.name
    if F90.read_bytes() != Path("trial/pristine").read_bytes():
        raise ValueError("Restore the uninstrumented source before running")
    if identity(exe)["sha256"] != identity(Path("trial") / ("release" + exe.suffix))["sha256"]:
        raise ValueError("Restore the uninstrumented build before running")
    out.mkdir(parents=True, exist_ok=False)
    host = inventory(exe, WIN)
    host.update(probe=identity(trial), source=identity(F90),
                mesh=identity(ROOT/"BESLE_ROOT"/MESH), material=identity(ROOT/"BESLE_ROOT"/MATERIAL))
    write(out/"host.json", host)
    shutil.copyfile("build/compile_commands.json", out/"build.json")
    template = (ROOT / "BESLE_ROOT/BESLE.nml").read_text()
    report = {}
    for case in ("legacy", "half", "auto-blas"):
        nml = template if case == "legacy" else half_input(template, 2)
        for name, mass, post, prog in (
            ("old", "inverse", "legacy", exe),
            ("old-probe", "inverse", "legacy", trial),
            ("new-probe", "ordered", "legacy", trial),
            ("current", "ordered", "balanced", exe),
        ):
            label = case + "/" + name
            dest = out / label
            for d in ("OOC", "Results", "Mesh/Box", "Material/Data/Isotropic"):
                (dest/d).mkdir(parents=True)
            for f in (MESH, MATERIAL):
                shutil.copyfile(ROOT/"BESLE_ROOT"/f, dest/f)
            (dest/"BESLE.nml").write_text(nml, encoding="ascii")
            env = ENV.copy()
            env.update(BESLE_MAX_STEPS="1", BESLE_DRM_MASS=mass, BESLE_STRESS_RECOVERY=post)
            env.pop("BESLE_LOCAL_SHARED_CPU", None)
            if case == "auto-blas":
                env.pop("OPENBLAS_CORETYPE", None)
            else:
                env["OPENBLAS_CORETYPE"] = "Sandybridge"
            print(label, flush=True)
            info = monitor([mpi, "-n", "2", prog], dest, env, dest, prog, 180)
            log = (dest/"BESLE.log").read_text(errors="replace")
            kernels = sorted(set(re.findall(r"\bCore:\s*([\w-]+)", log)))
            trace, result = dest/"recovery.bin", dest/"Results/Results_1.vtk"
            if (info["exit"] != 0 or len(kernels) != 1 or "TOTAL PROCESSING TIME" not in log
                    or (case != "auto-blas" and kernels != ["Sandybridge"])
                    or [int(k) for k in re.findall(r"STEP :\s*(\d+)", log)] != [1]
                    or "Active MPI processes: 2" not in log or "MUMPS ERROR" in log
                    or log.count("DRM mass ordered solve") != (10 if mass == "ordered" else 0)
                    or ("Stress recovery: balanced DGESV" in log) != (post == "balanced")
                    or set((dest/"Results").glob("*.vtk")) != {result}
                    or (prog == trial) != trace.exists()
                    or (trace.exists() and trace.stat().st_size != 8*(99+480*252))):
                raise ValueError(f"Incomplete diagnostic {label}")
            report[label] = dict(kernel=kernels[0], exit=info["exit"], binary=info["binary"],
                                 mass=mass, post=post, result=identity(result), nml=identity(dest/"BESLE.nml"),
                                 trace=identity(trace) if trace.exists() else None)
            write(out/"report.json", report)


if __name__ == "__main__":
    if sys.argv[1:] == ["prepare"]:
        if os.getenv("GITHUB_ACTIONS") != "true" or F90.read_bytes() != Path("trial/pristine").read_bytes():
            raise ValueError("Use a disposable checkout with the pristine backup")
        F90.write_text(instrument(F90.read_text()))
    elif sys.argv[1:] == ["run"]:
        run()
    else:
        raise SystemExit("Expected prepare or run")
