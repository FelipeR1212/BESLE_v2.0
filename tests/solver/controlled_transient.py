"""Full Linux reference runs for the installed reproducible transient profile."""
import shutil
import sys
from phase4 import exe, out, ENV, launch, inventory, write

def run(ranks):
    out.mkdir(parents=True)
    write(out/"host.json",inventory(exe,False))
    shutil.copyfile("build/compile_commands.json",out/"build.json")
    ENV.pop("BESLE_LOCAL_SHARED_CPU",None)
    ENV["BESLE_STRESS_RECOVERY"]="balanced"
    ENV["BESLE_DRM_MASS"]="ordered"
    label="balanced-fixed"
    result=launch(label,exe,ranks,"Sandybridge","",1080,True)
    write(out/"report.json",{label:result})
    log=(out/label/"BESLE.log").read_text(errors="replace")
    if (not result["completed"] or result["rank_traces"]!=ranks or
        log.count("DRM mass ordered solve, n=432 region=")!=10 or
        "Stress recovery: balanced DGESV" not in log or "legacy inverse" in log):
        raise SystemExit("Incomplete transient, recovery or runtime trace")
    report={label:result}
    if ranks==8:
        # Same executable, input, MPI size and BLAS. Exercise the shared-CPU
        # block against the ordinary freshly factored solution on Linux.
        import subprocess
        ENV["BESLE_LOCAL_SHARED_CPU"]="1"
        trial=launch("balanced-shared",exe,ranks,"Sandybridge","",1080,True)
        ENV.pop("BESLE_LOCAL_SHARED_CPU")
        report["balanced-shared"]=trial
        write(out/"report.json",report)
        trace=(out/"balanced-shared/BESLE.log").read_text(errors="replace")
        if (not trial["completed"] or trial["rank_traces"]!=8 or
            trace.count("DRM mass ordered solve, n=432 region=")!=10 or
            trace.count("Reuse transient LU factors")!=199 or
            trace.count("Initialize an instance of the package")!=1 or
            trace.count("Solution has been assembled on the host.")!=200 or
            trace.count("MUMPS shared CPU transient, single block of size 4320")!=1 or
            "Reuse transient LU factors" in log or log.count("Initialize an instance of the package")!=200):
            raise SystemExit("Incorrect LU reuse or incomplete control")
        subprocess.run([sys.executable,"tools/compare_vtk.py",out/label/"Results",
                        out/"balanced-shared/Results","--rtol","1e-6","--atol","1e-9",
                        "--max-relative-l2","1e-10","--report",out/"shared-check.json"],check=True)
    # Recheck the static MPI path in the same build without opting in to
    # transient recovery. The P0 result remains available if T3 fails.
    ENV.pop("BESLE_STRESS_RECOVERY",None)
    ENV.pop("BESLE_DRM_MASS",None)
    t3=launch("three-fixed",exe,ranks,"Sandybridge","",540)
    report["three-fixed"]=t3
    write(out/"report.json",report)
    trace=(out/"three-fixed/BESLE.log").read_text(errors="replace")
    if (not t3["completed"] or t3["rank_traces"]!=ranks or
        "Stress recovery: legacy inverse" not in trace or
        (ranks>4 and "Ordering based on SCOTCH" not in trace)):
        raise SystemExit("Incomplete T3 validation or inconsistent ordering")

    # Full P0 without restricting automatic dispatch. Store the comparison
    # before raising so every difference remains inspectable.
    if ranks==2:
        from acceptance import compare
        auto=launch("standard-auto",exe,ranks,None,"",1080,True)
        report["standard-auto"]=auto
        write(out/"report.json",report)
        trace=(out/"standard-auto/BESLE.log").read_text(errors="replace")
        if (not auto["completed"] or auto["rank_traces"]!=ranks or trace.count("DRM mass ordered solve, n=432 region=")!=10 or
            "Stress recovery: balanced DGESV" not in trace):
            raise SystemExit("Incomplete P0 standard profile")
        check=compare(out/label/"Results",out/"standard-auto/Results",200)
        write(out/"standard-vs-fixed.json",check)
        if check["status"]!="passed":
            raise SystemExit("P0 exceeded limits between profiles")

    from controlled_cases import collect_paired
    collect_paired(out,ranks=ranks)

if __name__=="__main__":
    run(int(sys.argv[1]))
