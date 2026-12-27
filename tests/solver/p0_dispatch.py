"""Paired OpenBLAS controls for the two-rank Windows P0 history experiment.

The native eight-run report remains intact. Never change an installed profile.
Record each requested kernel alongside the observed kernel on both ranks.
"""
import json
import re
from pathlib import Path

from runtime_inventory import identity

BUILDS = {"past-fast": "build-history", "current-fast": "build-fast", "standard": "build"}
INPUTS = ("BESLE.nml", "Mesh/Box/Transient.dat", "Material/Data/Isotropic/Material_9.dat")


def kernels(native):
    # Restrict the wide control to hosts that already selected a wide
    # kernel. On Zen, request Zen again as an explicit repeat. Both
    # families also use the same lower-width control on these x64 hosts.
    if native in ("Cooperlake", "SkylakeX"):
        return ("SkylakeX", "Sandybridge")
    if native in ("Zen", "Haswell"):
        return (native, "Sandybridge")
    return ()


def modules(runtime):
    return sorted((item["name"].lower(), item["sha256"]) for item in runtime["modules"].values())


def validate(native, fixed, name, log):
    if native["binary"] != fixed["binary"] or modules(native) != modules(fixed):
        raise ValueError("Binary or numerical libraries changed")
    if "OPENBLAS_CORETYPE" in native["settings"] or fixed["settings"] != dict(
            native["settings"], OPENBLAS_CORETYPE=name):
        raise ValueError("Expected a single dispatch setting change")
    for record in (native, fixed):
        if record["exit"] != 0 or len(record["rank_modules"]) != 2:
            raise ValueError("Incomplete rank observations")
        for paths in record["rank_modules"].values():
            libraries = [record["modules"][p]["name"].lower() for p in paths]
            if libraries.count("libopenblas.dll") != 1 or "msmpi.dll" not in libraries:
                raise ValueError("Incomplete MPI or BLAS trace")
    if re.findall(r"\bCore:\s*([\w-]+)", log) != [name, name]:
        raise ValueError("Requested and observed dispatch do not match")


def run(native_report):
    from phase4 import ENV, launch, out, write

    (native,) = native_report["past-fast"]["kernels"]
    requested = kernels(native)
    folder = out / "dispatch"
    folder.mkdir()
    report = dict(native=native, requested=requested, runs={})
    write(folder/"report.json", report)
    if not requested:
        print("No paired dispatch experiment for this host:", native, flush=True)
        return

    def record(path):
        return json.loads((path/"runtime.json").read_text())

    saved = ENV.copy()
    try:
        for kernel in requested:
            for label, build in BUILDS.items():
                ENV.clear()
                ENV.update(saved)
                if label != "standard":
                    ENV.update(BESLE_STRESS_RECOVERY="legacy", BESLE_DRM_MASS="inverse")
                solver = Path(build).resolve() / "bin/BESLE.exe"
                key = kernel + "/" + label
                result = launch("dispatch/"+key, solver, 2, kernel, "", 430, True)
                report["runs"][key] = result
                write(folder/"report.json", report)
                if not result["completed"] or result["rank_traces"] != 2:
                    raise ValueError("Incomplete P0 series: " + key)
                source, target = out/label, folder/key
                validate(record(source), record(target), kernel, (target/"BESLE.log").read_text(errors="replace"))
                for path in INPUTS:
                    if identity(source/path) != identity(target/path):
                        raise ValueError("Changed input: " + path)
    finally:
        ENV.clear()
        ENV.update(saved)
    print("Verified native and fixed libraries for", len(report["runs"]), "P0 controls", flush=True)
