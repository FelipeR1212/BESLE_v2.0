"""Match P0 across historical and current sources without installing diagnostic binaries."""
import os
from pathlib import Path
from shutil import copyfile
from phase4 import ENV, exe, out, inventory, write, launch
from runtime_inventory import identity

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
    if any(not r["completed"] or r["rank_traces"]!=2 for r in report.values()):
        raise SystemExit("A run or library trace is incomplete")
    if len({tuple(r["kernels"]) for r in report.values()})!=1:
        raise SystemExit("Different OpenBLAS dispatch across the same-machine trials")
    for name in ["BESLE.nml","Mesh/Box/Transient.dat","Material/Data/Isotropic/Material_9.dat"]:
        if len({identity(out/k/name)["sha256"] for k in report})!=1:
            raise SystemExit("Inconsistent inputs")
    # Keep numerical deltas available for the independent full-field comparison.
    print("Series ready for comparison:",list(report),report["past-fast"]["kernels"])

if __name__=="__main__":
    main()
