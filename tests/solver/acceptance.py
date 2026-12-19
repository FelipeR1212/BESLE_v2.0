"""Validate saved BESLE results. Missing, failed and passed criteria remain distinct.

This is a numerical gate, not a release command. Run on unpacked Actions data.
The 44 installed runs alone cannot establish cross-platform equivalence.
"""
import argparse
from collections import Counter
import contextlib
import hashlib
import io
import json
import math
from pathlib import Path
import subprocess
import sys

from regression import CASES, FACES, BIG, RAMP, metrics
from p2_face import area_check

COMPARATOR = Path(__file__).resolve().parents[2] / "tools/compare_vtk.py"
CONTROLLED = ("static", "transient", "legacy", "half", *FACES, "P2control", "shear", "groups1", "groups2")
TOLERANCE = dict(rtol=1e-6, atol=1e-9, max_relative_l2=1e-10)


def compare(left, right, steps):
    expected = {"Results.vtk"} if steps == 1 else {f"Results_{k}.vtk" for k in range(1, steps+1)}
    for root in (left, right):
        found = {p.name for p in root.glob("*.vtk")}
        if not found:
            return dict(status="missing", reason=f"No VTK in {root}")
        if found != expected and not (steps == 1 and found == {"Results_1.vtk"}):
            return dict(status="failed", reason=f"Unexpected VTK set in {root}")
    cmd = [sys.executable, str(COMPARATOR), str(left), str(right)]
    for name, limit in TOLERANCE.items():
        cmd.extend(["--"+name.replace("_","-"), str(limit)])
    p = subprocess.run(cmd, capture_output=True, text=True)
    if p.returncode not in (0,1) or not p.stdout.strip():
        raise RuntimeError(p.stderr or "Comparator unavailable")
    result = json.loads(p.stdout)
    if (result["status"] == "passed") != (p.returncode == 0):
        raise RuntimeError("Comparator status and exit code disagree")
    return {k: result[k] for k in ("status","files","tokens","violations","relative_l2_error","structural_errors")}


def guide(ux):
    if ux is None:
        return dict(status="missing")
    error = abs(ux/4.926e-6-1)
    return dict(status="passed" if error <= 0.005 else "failed",
                measured_m=ux, target_m=4.926e-6, relative_error=error, limit=0.005)


def full_general(root):
    log = root/"BESLE.log"
    if not log.is_file():
        return dict(status="missing",reason="No full General log")
    text = log.read_text(errors="replace")
    if "MUMPS ERROR" in text:
        return dict(status="failed",reason="MUMPS error")
    if "TOTAL PROCESSING TIME" not in text or not (root/"steps.json").is_file():
        return dict(status="missing",reason="No completed 50-step verification")
    steps = json.loads((root/"steps.json").read_text())
    files = {p.name for p in (root/"Results").glob("*.vtk")}
    if len(steps)!=50 or files!={f"Results_{i}.vtk" for i in range(1,51)}:
        return dict(status="failed",reason="Incomplete sequence")
    for i, data in enumerate(steps,1):
        raw=(root/f"Results/Results_{i}.vtk").read_bytes()
        if data["step"]!=i or hashlib.sha256(raw).hexdigest()!=data["sha256"]:
            return dict(status="failed",reason=f"Step or hash mismatch at {i}")
        for key in ("Disp","Sigma_ij"):
            if not 0 < data[key] < math.inf:
                return dict(status="failed",reason=f"Missing or nonfinite {key} at {i}")
    return dict(status="passed",steps=50)


def installed_checks(root, checks):
    # Independently recompute the reference metrics from the actual VTK files.
    summary = root/"summary.json"
    data = json.loads(summary.read_text(encoding="utf-8-sig")) if summary.is_file() else {}
    for n in (2,4,8):
        for name in CASES+FACES+((RAMP,BIG) if n==8 else ()):
            key=f"n{n}/{name}"
            case=root/key
            row=dict(status="missing")
            out={}
            if key in data.get("errors",{}):
                row=dict(status="failed",reason=data["errors"][key])
            elif key in data.get("cases",{}):
                try:
                    with contextlib.redirect_stdout(io.StringIO()):
                        out=metrics(name,case,n,True)
                    row=dict(status="passed",steps=out["steps"],sigma11_MPa=out["sigma11_MPa"])
                except (OSError,ValueError,KeyError,IndexError,ZeroDivisionError) as e:
                    row=dict(status="failed",reason=str(e))
            checks["installed/"+key]=row
            if name in ("P2A","P2B"):
                checks["P2-mean/"+key]=guide(out.get("ux"))
                checks["P2-area/"+key]=area_check(out.get("initial_face"))
            if name=="static_shear":
                uz=out.get("mean_uz_m")
                checks["shear-Z/"+key]=dict(status="missing" if uz is None else
                                             "passed" if abs(uz)<=1e-5 else "failed",mean_uz_m=uz)
    return data.get("binary_sha256")


def trial_pairs():
    for ranks in (2, 4, 8):
        yield f"fixed-{ranks}", f"auto-{ranks}"
    for mode in ("fixed", "auto"):
        for ranks in (4, 8):
            yield f"{mode}-2", f"{mode}-{ranks}"


def installed_profiles(folder, linux, binary, checks):
    from check_profiles import check
    root = folder / "corrected"
    record, commands = root / "release-profile.json", root / "compile_commands.json"
    profile = dict(status="missing")
    if record.is_file() and commands.is_file():
        data = json.loads(record.read_text())
        verified = check(root, "strict", 22)
        ok = (data["profile"] == "strict" and binary and
              data["sha256"] == dict.fromkeys(("build", "stage", "installed", "manifest"), binary) and
              data["units"] == sorted(verified) and
              data["command_sha256"] == hashlib.sha256(commands.read_bytes()).hexdigest())
        profile = dict(status="passed" if ok else "failed", units=len(verified))
    checks["package/profile"] = profile
    bench = root / "half-load"
    log = bench / "summary.json"
    if not log.is_file():
        checks["installed-kernel/provenance"] = dict(status="missing")
        return
    data = json.loads(log.read_text())
    keys = {item for pair in trial_pairs() for item in pair}
    good = binary and data["host"]["binary"]["sha256"] == binary and set(data["cases"]) == keys
    for key in sorted(keys):
        run = data["cases"].get(key, {})
        saved = (("nml", "BESLE.nml"), ("effective", "Results/run_parameters.txt"), ("vtk", "Results/Results_1.vtk"))
        for label, path in saved:
            file = bench / key / path
            if not file.is_file() or hashlib.sha256(file.read_bytes()).hexdigest() != (run.get(label) or {}).get("sha256"):
                good = False
        mode, ranks = key.split("-")
        actual = run.get("observed_kernels", [])
        expected = "automatic" if mode == "auto" else "Sandybridge"
        if (run.get("mpi_processes") != int(ranks) or run.get("requested_kernel") != expected or
                len(actual) != 1 or (mode == "fixed" and actual != [expected]) or
                run.get("threads") != dict.fromkeys(("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"), "1")):
            good = False
    checks["installed-kernel/provenance"] = dict(status="passed" if good else "failed")
    for left, right in trial_pairs():
        checks[f"installed-kernel/{left}-vs-{right}"] = compare(bench/left/"Results", bench/right/"Results", 1)
    for mode, ref in (("auto", "auto-blas"), ("fixed", "half")):
        checks[f"installed-kernel/linux-vs-{mode}"] = compare(linux/ref/"Results", bench/f"{mode}-2"/"Results", 1)


def evaluate(inputs):
    checks={}
    ref=inputs.package/"reference"
    binary=installed_checks(ref,checks)
    installed_profiles(inputs.package, inputs.linux, binary, checks)
    for n in (4,8):
        checks[f"three-regions/2-vs-{n}"]=compare(ref/"n2/multireg_tension/Results",
                                                  ref/f"n{n}/multireg_tension/Results",1)
    for name in CONTROLLED+("auto-blas",):
        kind="automatic" if name=="auto-blas" else "controlled"
        checks[f"{kind}/{name}"]=compare(inputs.linux/name/"Results",inputs.windows/name/"Results",
                                         2 if name in ("groups1","groups2") else 1)
    for name in CASES+FACES+(RAMP,BIG):
        key=("n8/" if name in (RAMP,BIG) else "n4/")+name
        steps=50 if name==RAMP else 3 if name=="transient3" else 1
        checks["cross/"+key]=compare(inputs.linux/"reference"/key/"Results",ref/key/"Results",steps)
    for item,n in (("installed-results",1),("runtime-edit/modified-results",200)):
        source=inputs.baseline/"runtime-edit/BESLE-used.nml"
        candidate=inputs.package/"runtime-edit/BESLE-used.nml"
        if n>1 and (not source.is_file() or not candidate.is_file()):
            checks["P0/"+item]=dict(status="missing",reason="Edited case inputs absent")
        elif n>1 and source.read_bytes()!=candidate.read_bytes():
            checks["P0/"+item]=dict(status="failed",reason="Different edited-case inputs")
        else:
            checks["P0/"+item]=compare(inputs.baseline/item,inputs.package/item,n)
    for platform in ("linux","windows"):
        path=inputs.general/("general-"+platform)
        checks["P3/"+platform]=full_general(path)
    checks["P3/comparison"]=compare(inputs.general/"general-linux/Results",inputs.general/"general-windows/Results",50)
    for rank in (2,4,8):
        checks[f"P2-pair/n{rank}"]=compare(ref/f"n{rank}/P2A/Results",ref/f"n{rank}/P2B/Results",1)
    internal = [f"{name}/n{rank}/P2{mode}" for name in ("installed","P2-area")
                for rank in (2,4,8) for mode in ("A","B")] + [f"P2-pair/n{n}" for n in (2,4,8)]
    return dict(status="passed" if all(x["status"]=="passed" for x in checks.values()) else "blocked",
                p2_internal="passed" if all(checks[k]["status"]=="passed" for k in internal) else "blocked",
                scope="numerical checks only", binary_sha256=binary, tolerances=TOLERANCE, checks=checks)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("package","baseline","windows","linux","general","output"):
        parser.add_argument("--"+name,required=True,type=Path)
    inputs=parser.parse_args()
    report=evaluate(inputs)
    inputs.output.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    for group in sorted({key.split("/")[0] for key in report["checks"]}):
        counts=Counter(row["status"] for key,row in report["checks"].items() if key.startswith(group+"/"))
        print(group,dict(counts))
    print("Numerical review:",report["status"])
    return 0 if report["status"]=="passed" else 1


if __name__=="__main__":
    sys.exit(main())
