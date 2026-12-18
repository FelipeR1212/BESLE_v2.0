"""Verify the actual GNU Fortran commands of the solver, including the installable target."""
import json
from pathlib import Path
import sys


def check(folder, profile, expected):
    rows = json.loads((folder / "compile_commands.json").read_text())
    entries = {}
    for row in rows:
        command = row["command"].replace("\\", "/")
        if "CMakeFiles/BESLE.dir/" not in command:
            continue
        name = Path(row["file"].replace("\\", "/")).name
        if name in entries:
            raise ValueError(f"Duplicate compile command for {name}")
        options = command.split()
        required = {"-ffp-contract=off"}
        math = "-fno-fast-math"
        if profile == "debug":
            required.update("-g -Wall -fcheck=bounds -fbacktrace -finit-real=snan "
                            "-finit-integer=-99999 -ffpe-trap=invalid,zero,overflow".split())
        elif profile == "bounds":
            required.update(["-fcheck=bounds", "-fbacktrace"])
        elif profile == "fast":
            required.add("-ffast-math")
            if name not in ("Model_inputs.f90", "Set_parameters.f90"):
                math = "-ffast-math"
        optim = [x for x in options if x.startswith("-O")]
        modes = [x for x in options if x in ("-fno-fast-math", "-ffast-math")]
        contracts = [x for x in options if x.startswith("-ffp-contract=")]
        bounds = any(x == "-fbounds-check" or x.startswith("-fcheck=") for x in options)
        if (bounds != (profile in ("bounds", "debug")) or not required.issubset(options) or not optim or
                optim[-1] != ("-O0" if profile == "debug" else "-O3") or
                not modes or modes[-1] != math or
                (profile != "fast" and "-ffast-math" in modes) or
                contracts[-1:] != ["-ffp-contract=off"]):
            raise ValueError(f"Unexpected {profile} command for {name}: {command}")
        entries[name] = math
    if len(entries) != expected:
        raise ValueError(f"Expected {expected} {profile} solver units, got {len(entries)}")
    print(f"PASS: {profile} arithmetic and optimization verified in {len(entries)} units")
    return entries


if __name__ == "__main__":
    base = Path(sys.argv[1])
    summary = {k: check(base / k, k, 22) for k in ("strict", "debug", "fast", "bounds")}
    if any(summary[k].keys() != summary["strict"].keys() for k in summary):
        raise ValueError("Solver profiles do not cover the same files")
    if (base / "baseline-strict").is_dir():
        summary["baseline-strict"] = check(base / "baseline-strict", "baseline-strict", 20)
    (base / "profiles.json").write_text(json.dumps(summary, indent=2) + "\n")
