"""Match P0 across historical and current sources without installing diagnostic binaries."""
from pathlib import Path
from shutil import copyfile
from phase4 import ENV, exe, out, inventory, write, launch
from runtime_inventory import identity
from p0_dispatch import run as dispatch_controls

def main():
    # Keep the math matched to the historical build for all four trials.
    ENV.update(BESLE_STRESS_RECOVERY="legacy", BESLE_DRM_MASS="inverse")
    out.mkdir(parents=True)
    h=inventory(exe,True)
    h["suite"]="P0 history matrix"
    h["historical_commit"]="f338c966fc9357b2915934f80e24dcbf901d646a"
    write(out/"host.json",h)
    report={}
    for label,build in (("current-strict","build"),("current-fast","build-fast"),
                        ("past-fast","build-history"),("past-strict","build-history-strict")):
        solver=Path(build).resolve()/"bin/BESLE.exe"
        copyfile(Path(build)/"compile_commands.json",out/(build+".json"))
        # All four builds run with the native dispatch on this machine.
        report[label]=launch(label,solver,2,None,"",430,True)
        write(out/"report.json",report)
    # Same strict executable and native BLAS. Change one factor at a time
    # to isolate local recovery, regional assembly and their interaction.
    for label, recovery, mass in (
        ("balanced-inverse", "balanced", "inverse"),
        ("legacy-ordered", "legacy", "ordered"),
        ("balanced-transpose", "balanced", "solve"),
        ("standard", None, None),
    ):
        for key, value in (("BESLE_STRESS_RECOVERY", recovery), ("BESLE_DRM_MASS", mass)):
            if value is None:
                ENV.pop(key, None)
            else:
                ENV[key] = value
        report[label] = launch(label, exe, 2, None, "", 430, True)
        write(out/"report.json", report)
        text = (out/label/"BESLE.log").read_text(errors="replace")
        expected = "legacy inverse" if recovery == "legacy" else "balanced DGESV"
        count = 0 if mass == "inverse" else 10
        method = "transpose" if mass == "solve" else "ordered"
        if ("Stress recovery: " + expected not in text or text.count("DRM mass ") != count or
                text.count(f"DRM mass {method} solve, n=432 region=") != count):
            raise SystemExit("Unexpected solver method for " + label)
    if any(not r["completed"] or r["rank_traces"]!=2 for r in report.values()):
        raise SystemExit("A run or library trace is incomplete")
    if len({tuple(r["kernels"]) for r in report.values()})!=1:
        raise SystemExit("Different OpenBLAS dispatch across the same-machine trials")
    for name in ["BESLE.nml","Mesh/Box/Transient.dat","Material/Data/Isotropic/Material_9.dat"]:
        if len({identity(out/k/name)["sha256"] for k in report})!=1:
            raise SystemExit("Inconsistent inputs")
    # Retain native histories even if this CPU only supports the narrower pair.
    dispatch_controls(report)
    # Keep numerical deltas available for the independent full-field comparison.
    print("Series ready for comparison:",list(report),report["past-fast"]["kernels"])

if __name__=="__main__":
    main()
