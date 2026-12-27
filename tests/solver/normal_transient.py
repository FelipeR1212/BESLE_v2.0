"""Re-run P0 with both the probe's mass option and the controlled profile."""
import re
import shutil

from phase4 import ENV, WIN, exe, inventory, launch, out, write


def run():
    out.mkdir(parents=True)
    write(out/"host.json", inventory(exe, WIN))
    shutil.copyfile("build/compile_commands.json", out/"build.json")
    for option in ("BESLE_STATIC_DATUM", "BESLE_LOCAL_SHARED_CPU"):
        ENV.pop(option, None)
    report = {}
    for mass in ("inverse", "ordered"):
        ENV.update(BESLE_STRESS_RECOVERY="balanced", BESLE_DRM_MASS=mass)
        label = "balanced-"+mass
        info = launch(label, exe, 2, "Sandybridge", "", 1080, True)
        report[label] = info
        write(out/"report.json", report)
        log = (out/label/"BESLE.log").read_text(errors="replace")
        solves = re.findall(r"DRM mass (\w+) solve, n=(\d+) region=(\d+)", log)
        expected = [("ordered", "432", str(i)) for i in range(1, 11)] if mass == "ordered" else []
        if (not info["completed"] or info["rank_traces"] != 2 or solves != expected or
                log.count("DRM mass ") != len(expected) or "mean-Z datum" in log or
                "Stress recovery: balanced DGESV" not in log or "legacy inverse" in log):
            raise ValueError("Incomplete P0 run or wrong solver options for "+label)


if __name__ == "__main__":
    run()
