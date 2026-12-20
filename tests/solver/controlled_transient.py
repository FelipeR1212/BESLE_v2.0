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

if __name__=="__main__":
    run(int(sys.argv[1]))
