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
            if name=="static_shear":
                uz=out.get("mean_uz_m")
                checks["shear-Z/"+key]=dict(status="missing" if uz is None else
                                             "passed" if abs(uz)<=1e-5 else "failed",mean_uz_m=uz)
    return data.get("binary_sha256")


def evaluate(inputs):
    checks={}
    ref=inputs.package/"reference"
    binary=installed_checks(ref,checks)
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
    return dict(status="passed" if all(x["status"]=="passed" for x in checks.values()) else "blocked",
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
