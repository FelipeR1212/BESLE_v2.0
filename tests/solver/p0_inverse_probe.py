"""Capture each P0 local operator and its computed inverse in disposable CI builds."""
from pathlib import Path
import os
import re
import shutil
import sys

BASE = "3342582616c78ac9d42b4309bcf4118552a743bf"
CURRENT = "f4357227fb406e251fdd1fa44f313f062b96928c"
CASES = ("legacy", "half", "auto-blas", "auto-full")
F90 = Path("BESLE_ROOT/src/Response_S_S.f90")
FILES = ("Mesh/Box/Transient.dat", "Material/Data/Isotropic/Material_9.dat")
# Each tuple identifies a source, its mass method, recovery method, and trace flag.
MODES = {
    "reference": ("ref", "inverse", "legacy", False),
    "reference-trace": ("ref", "inverse", "legacy", True),
    "matched": ("now", "inverse", "legacy", False),
    "balanced-inverse": ("now", "inverse", "balanced", False),
    "ordered-legacy": ("now", "ordered", "legacy", False),
    "ordered-trace": ("now", "ordered", "legacy", True),
    "standard": ("now", "ordered", "balanced", False),
}
# Header with 9 interpolation coefficients, then A, A^-1, B and computed X.
TRACE_BYTES = 8 * (9 + 480 * (225 + 225 + 45 + 45))


def instrument(source):
    def edit(anchor, replacement):
        nonlocal source
        if source.count(anchor) != 1:
            raise ValueError("Missing or repeated probe anchor " + anchor)
        source = source.replace(anchor, replacement)

    decl = "    REAL(8) :: trac(3), sigma_el(3,6)"
    edit(decl, decl + """
    REAL(8) :: capture_matrix(15,15), capture_rhs(15,3), capture_x(15,3)
    INTEGER, SAVE :: captured=0, capture_unit""")
    factor = "    CALL DGETRF(M, N1, Mat, LDA, IPIV, INFO)"
    edit(factor, "    capture_matrix=Mat\n" + factor)
    product = "        x_el_aux = MATMUL(Mat,vec)"
    edit(product, product + """
        capture_rhs(:,i)=vec(:,1)
        capture_x(:,i)=x_el_aux(:,1)""")
    edit("END SUBROUTINE gradient_u", """    IF (captured==0) THEN
        OPEN(NEWUNIT=capture_unit,file="local.bin",form="unformatted",access="stream",status="new",action="write")
        WRITE(capture_unit) N_Geo_nodes2
    END IF
    captured=captured+1
    IF (el/=captured .OR. captured>480 .OR. nnos_el/=3) ERROR STOP "Unexpected trace order"
    WRITE(capture_unit) capture_matrix, Mat, capture_rhs, capture_x
    IF (captured==480) CLOSE(capture_unit)
END SUBROUTINE gradient_u""")
    return source


def prepare():
    if os.getenv("GITHUB_ACTIONS") != "true":
        raise ValueError("Isolated build required")
    for label, folder in (("ref", Path("reference-phase2")), ("now", Path("."))):
        path = folder / F90
        if path.read_bytes() != Path("trial", label, "pristine").read_bytes():
            raise ValueError("Missing pristine source")
        path.write_text(instrument(path.read_text()))


def run():
    import subprocess
    from phase4 import ENV, ROOT, WIN, exe, mpi, monitor, out, write
    from runtime_inventory import identity, inventory

    def revision(path):
        return subprocess.check_output(["git", "-C", str(path), "rev-parse", "HEAD"], text=True).strip()

    out.mkdir(parents=True)
    host = inventory(exe, WIN)
    host["reference_commit"] = revision("reference-phase2")
    if host["reference_commit"] != BASE:
        raise ValueError("Unexpected reference")
    binaries = {}
    for label, folder, build in (("ref", ROOT/"reference-phase2", "build-phase2-strict"),
                                 ("now", ROOT, "build")):
        trial = ROOT/"trial"/label
        source = folder/F90
        binary = ROOT/build/"bin"/exe.name
        if source.read_bytes() != (trial/"pristine").read_bytes() or (
                identity(binary)["sha256"] != identity(trial/("release"+exe.suffix))["sha256"]):
            raise ValueError("Restore original sources and executables first")
        binaries[label, False] = binary
        binaries[label, True] = trial/exe.name
        host[label] = dict(source=identity(source), binary=identity(binary), trace=identity(trial/exe.name))
        shutil.copyfile(ROOT/build/"compile_commands.json", out/(label+"-build.json"))
    write(out/"host.json", host)
    fixtures = (ROOT/"tests/solver/config/legacy.nml").read_text()
    current = (ROOT/"BESLE_ROOT/BESLE.nml").read_text()
    report = {}
    for case in CASES:
        for name, (label, mass, post, trace) in MODES.items():
            key = case+"/"+name
            dest = out/key
            prog = binaries[label, trace]
            for d in ("OOC", "Results", "Mesh/Box", "Material/Data/Isotropic"):
                (dest/d).mkdir(parents=True)
            for path in FILES:
                shutil.copyfile(ROOT/"BESLE_ROOT"/path, dest/path)
            text = fixtures if label == "ref" or case in ("legacy", "auto-full") else current
            if text.count("1.0000000000000000d8") != 1:
                raise ValueError("Unexpected reference load")
            if case in ("half", "auto-blas"):
                text = text.replace("1.0000000000000000d8", "5.0000000000000000d7")
            (dest/"BESLE.nml").write_text(text, encoding="ascii")
            env = ENV.copy()
            env["BESLE_MAX_STEPS"] = "1"
            if name != "standard":
                env.update(BESLE_DRM_MASS=mass, BESLE_STRESS_RECOVERY=post)
            if not case.startswith("auto-"):
                env["OPENBLAS_CORETYPE"] = "Sandybridge"
            print(key, flush=True)
            info = monitor([mpi, "-n", "2", prog], dest, env, dest, prog, 180)
            log = (dest/"BESLE.log").read_text(errors="replace")
            cores = re.findall(r"\bCore:\s*([\w-]+)", log)
            data = dest/"local.bin"
            result = dest/"Results/Results_1.vtk"
            if (info["exit"] or "TOTAL PROCESSING TIME" not in log or "MUMPS ERROR" in log
                    or re.findall(r"Active MPI processes:\s*(\d+)", log) != ["2"]
                    or re.findall(r"STEP :\s*(\d+)", log) != ["1"] or len(set(cores)) != 1
                    or ("OPENBLAS_CORETYPE" in env and cores[0] != "Sandybridge")
                    or log.count("DRM mass ordered solve") != (10 if mass == "ordered" else 0)
                    or ("Stress recovery: balanced DGESV" in log) != (post == "balanced")
                    or set((dest/"Results").glob("*.vtk")) != {result}
                    or data.exists() != trace or (trace and data.stat().st_size != TRACE_BYTES)):
                raise ValueError("Incomplete diagnostic " + key)
            report[key] = dict(kernel=cores[0], binary=info["binary"], mass=mass, post=post,
                               nml=identity(dest/"BESLE.nml"), vtk=identity(result),
                               data=identity(data) if trace else None)
            write(out/"report.json", report)


if __name__ == "__main__":
    if sys.argv[1:] == ["prepare"]:
        prepare()
    elif sys.argv[1:] == ["run"]:
        run()
    else:
        raise SystemExit("Expected prepare or run")
