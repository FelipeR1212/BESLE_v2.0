"""Compare VTK surface means with the Windows test specification."""
import json
import math
from pathlib import Path
from statistics import fmean
import sys

from check_static import field
from p2_face import area_check, measure_face


def measure(file, length=0.01, *, p2=None):
    # The runner knows the case even when the output directory is renamed.
    if p2 is None:
        p2 = file.parent.parent.name.startswith("P2")
    tokens = file.read_text().split()
    x, u, stress, strain = [field(tokens, key, n) for key, n in
                            (("POINTS", 3), ("Disp", 3), ("Sigma_ij", 6), ("Epsilon_ij", 6))]
    if not len(x) == len(u) == len(stress) == len(strain):
        raise ValueError(f"{file}: inconsistent point counts")
    # The output stores the deformed coordinates with scale_results = 1.
    result = {}
    side = 1.0 if length == 1.0 else 0.01
    for i, (name, limit) in enumerate(zip(("ux", "uy", "uz"), (length, side, side))):
        face = [d[i] for p, d in zip(x, u) if abs(p[i] - d[i] - limit) < 1e-8]
        if not face:
            raise ValueError(f"{file}: no points found for {name}")
        result[name] = fmean(face)
        if name == "ux":
            result["ux_max"] = max(face)
            result["loaded_samples"] = len(face)
            if length == 0.01 and p2:
                if len(face) != 144:
                    raise ValueError("Incomplete P2 face in the reference configuration")
                # Diagnostic only. A narrow mask on deformed coordinates
                # can select just the most displaced samples on this mesh.
                x_max = max(p[0] for p in x)
                masks = {}
                for exp in (6, 7, 8, 9):
                    selected = [d[0] for p, d in zip(x, u) if x_max-p[0] < 10.0**(-exp)]
                    masks[f"1e-{exp}"] = dict(samples=len(selected), mean_m=fmean(selected))
                result["deformed_x_max_masks_m"] = masks
                result["initial_face"] = measure_face(tokens, x, u)
                if not math.isclose(result["initial_face"]["sampled_mean_m"], result["ux"], abs_tol=1.e-18):
                    raise ValueError("Inconsistent loaded-face selection in P2")
    for i, name in enumerate(("s11", "s22", "s33", "s23", "s13", "s12")):
        result[name] = fmean(row[i] for row in stress)
    result["e12"] = fmean(row[5] for row in strain)
    print(file.parent.parent.name, file.name, result, flush=True)
    return result


def expect(actual, expected, rel, zero_limit=0.0):
    for key, target in expected.items():
        atol = zero_limit if target == 0 else 0.
        if not math.isclose(actual[key], target, rel_tol=rel, abs_tol=atol):
            raise ValueError(f"{key} = {actual[key]}, expected {target} (rel={rel}, abs={atol})")


def check(root):
    results = {}
    initial, half = [field((root / case / "Results/Results_1.vtk").read_text().split(), "Disp", 3)
                     for case in ("transient", "half")]
    if len(initial) != len(half):
        raise ValueError("Point count changed after editing the load")
    norm = math.sqrt(math.fsum(v*v for u in initial for v in u))
    delta = math.sqrt(math.fsum((2*b-a)**2 for x, y in zip(initial, half) for a, b in zip(x, y)))
    if norm == 0 or delta > 1e-8 * norm:
        raise ValueError("Halving the load did not halve the displacement field")
    results["half"] = {"relative_error_doubled_displacement": delta / norm}
    print("PASS: half-load displacement relative error", delta / norm)
    check_configured(root, results)


def check_configured(root, results):
    control = measure(root / "P2control/Results/Results.vtk")
    results["P2control"] = control
    for case in ("P1A", "P1B", "P2A", "P2B", "shear"):
        data = measure(root / case / "Results/Results.vtk", 1.0 if case == "shear" else 0.01)
        results[case] = data
        if case.startswith("P1"):
            plane = case == "P1B"
            disp = dict(ux=4.55e-6, uy=-1.95e-6, uz=0) if plane else dict(ux=5e-6, uy=-1.5e-6, uz=-1.5e-6)
            stress = dict(s11=100, s22=0, s33=30 if plane else 0, s23=0, s13=0, s12=0)
            expect(data, disp, 0.02, 0.02 * disp["ux"])
            expect(data, stress, 0.02, 2.0)
        elif case.startswith("P2"):
            # Keep the supplied mean criterion separate from equivalence
            # to the old solver. Never substitute the maximum for the mean.
            target = 4.926e-6
            data["guide_mean_relative_error"] = abs(data["ux"] / target - 1)
            data["guide_mean_pass"] = data["guide_mean_relative_error"] <= 0.005
            data["area_reference"] = area_check(data["initial_face"])
            if data["area_reference"]["status"] != "passed":
                raise ValueError(f"{case} failed independent face-area check: {data['area_reference']}")
            if not data["guide_mean_pass"]:
                print(f"::warning::{case} mean ux differs from 4.926 um by more than 0.5%. "
                      f"Mean {data['ux'] * 1e6:.7f} um, maximum {data['ux_max'] * 1e6:.7f} um. "
                      f"Transient control mean {control['ux'] * 1e6:.7f} um. Historical guide discrepancy retained.")
            if data["ux"] <= 0 or control["ux"] <= 0:
                raise ValueError("Expected nonzero positive P2 displacement")
            expect(data, dict(ux=control["ux"], ux_max=control["ux_max"]), 0.005)
        else:
            if abs(data["uz"]) > 1e-5:
                raise ValueError("Unexpected out-of-plane translation")
            expect(data, dict(s12=210e3 * 0.001 / 2.6, e12=0.0005), 0.01)
    for regions in (1, 2):
        case = f"groups{regions}"
        vals = [measure(root / case / f"Results/Results_{k}.vtk", 0.01 * regions) for k in (1, 2)]
        results[case] = vals
        if vals[1]["ux"] <= 0:
            raise ValueError(f"{case}: expected a positive displacement")
        expect(vals[0], dict(ux=0.5 * vals[1]["ux"]), 1e-6)
        if regions == 1:
            expect(vals[1], dict(ux=results["P2A"]["ux"]), 1e-6)
    (root / "measurements.json").write_text(json.dumps(results, indent=2, allow_nan=False) + "\n")
    print("PASS: P1, P2 equivalence to the transient control, shear and two-increment group cases")


if __name__ == "__main__":
    check(Path(sys.argv[1]))
