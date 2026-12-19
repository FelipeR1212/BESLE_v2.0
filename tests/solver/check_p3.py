"""Check every step in the unmodified 57-region General example."""
import hashlib
import json
import math
from pathlib import Path
import re
import sys

from check_static import field


def check(root, ranks=8):
    if ranks not in (2, 4, 8):
        raise ValueError("Expected 2, 4 or 8 MPI processes")
    log = (root / "BESLE.log").read_text(errors="replace")
    steps = list(range(1, 51))
    frontal = "Static solver: frontal LU" in log
    if frontal:
        residuals = re.findall(r"FRONT residual (\d+)\s+(\S+)\s+(\S+)", log)
        if (log.count("FRONT factorized order and peak front bytes 77760 ") != 1 or
                "FRONT verified right-hand sides: 50" not in log or
                [int(i) for i in re.findall(r"Frontal verified load (\d+)", log)] != steps or
                [int(i) for i, _, _ in residuals] != steps or
                any(not 0 <= float(v) <= 1e-10 or not math.isfinite(float(absval))
                    for _, v, absval in residuals)):
            raise ValueError("Incomplete or inaccurate frontal sequence")
    elif log.count("Reuse static LU factors") != 49 or log.count("Initialize an instance of the package") != 1:
        raise ValueError("Expected one MUMPS factorization and 49 reuses")
    if ([int(s) for s in re.findall(r"STEP :\s*(\d+)", log)] != steps or
            "TOTAL PROCESSING TIME" not in log or f"Active MPI processes: {ranks}\n" not in log or
            "MUMPS ERROR" in log or "BESLE ABORTED" in log):
        raise ValueError(f"Expected 50 steps with one LU factorization on {ranks} ranks")
    results = root / "Results"
    if {p.name for p in results.glob("*.vtk")} != {f"Results_{i}.vtk" for i in steps}:
        raise ValueError("Unexpected or missing VTK files")
    rows = []
    for i in steps:
        raw = (results / f"Results_{i}.vtk").read_bytes()
        tokens = raw.decode("ascii").split()
        summary = {"step": i, "sha256": hashlib.sha256(raw).hexdigest()}
        summary["solver"] = "frontal" if frontal else "MUMPS"
        if frontal:
            summary["backward_error"] = float(residuals[i-1][1])
        for key, nc in (("POINTS", 3), ("Disp", 3), ("Sigma_ij", 6), ("Epsilon_ij", 6), ("sigma_VM", 1)):
            data = field(tokens, key, nc)
            if len(data) != 25920:
                raise ValueError(f"Step {i}, {key}: expected 25920 samples")
            summary[key] = math.sqrt(math.fsum(v*v for row in data for v in row))
        if not 0 < summary["Disp"] < math.inf or not 0 < summary["Sigma_ij"] < math.inf:
            raise ValueError(f"Step {i} has no finite, non-zero response")
        rows.append(summary)
    (root / "steps.json").write_text(json.dumps(rows, indent=2, allow_nan=False) + "\n")
    print("PASS: 50 nonzero static solutions", rows[0], rows[-1])


if __name__ == "__main__":
    check(Path(sys.argv[1]), int(sys.argv[2]) if len(sys.argv)>2 else 8)
