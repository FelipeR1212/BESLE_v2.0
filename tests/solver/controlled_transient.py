"""Full Linux reference runs for the installed reproducible transient profile."""
import shutil
import sys
from phase4 import exe, out, ENV, launch, inventory, write

def run(ranks):
    out.mkdir(parents=True)
    write(out/"host.json",inventory(exe,False))
    shutil.copyfile("build/compile_commands.json",out/"build.json")
    ENV["BESLE_STRESS_RECOVERY"]="balanced"
    label="balanced-fixed"
    result=launch(label,exe,ranks,"Sandybridge","",1080,True)
    write(out/"report.json",{label:result})
    log=(out/label/"BESLE.log").read_text(errors="replace")
    if (not result["completed"] or result["rank_traces"]!=ranks or
        "Stress recovery: balanced DGESV" not in log or "legacy inverse" in log):
        raise SystemExit("Incomplete transient, recovery or runtime trace")
    # Recheck the static MPI path in the same build without opting in to
    # transient recovery. The P0 result remains available if T3 fails.
    ENV.pop("BESLE_STRESS_RECOVERY",None)
    t3=launch("three-fixed",exe,ranks,"Sandybridge","",540)
    write(out/"report.json",{label:result,"three-fixed":t3})
    trace=(out/"three-fixed/BESLE.log").read_text(errors="replace")
    if (not t3["completed"] or t3["rank_traces"]!=ranks or
        "Stress recovery: legacy inverse" not in trace or
        (ranks>4 and "Ordering based on SCOTCH" not in trace)):
        raise SystemExit("Incomplete T3 validation or inconsistent ordering")

if __name__=="__main__":
    run(int(sys.argv[1]))
