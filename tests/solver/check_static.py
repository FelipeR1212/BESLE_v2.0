"""Verify the static fallback on the unit cube using the actual VTK fields."""
import math
from pathlib import Path
from statistics import fmean
import sys


def field(tokens, name, width):
    start = tokens.index(name) + 1
    if name != "POINTS":
        if int(tokens[start]) != width:
            raise ValueError(f"Unexpected number of components in {name}")
        start += 1
    count = int(tokens[start])
    start += 2
    data = [float(x.replace("D", "E")) for x in tokens[start:start + count * width]]
    if count < 1 or len(data) != count * width or not all(map(math.isfinite, data)):
        raise ValueError(f"Missing or nonfinite values in {name}")
    return [data[i:i + width] for i in range(0, len(data), width)]


def check(file):
    tokens = file.read_text().split()
    points = field(tokens, "POINTS", 3)
    disp = field(tokens, "Disp", 3)
    stress = field(tokens, "Sigma_ij", 6)
    if len(points) != len(disp) or len(points) != len(stress):
        raise ValueError("Inconsistent VTK point counts")
    # Output coordinates include the displacement at the default scale of 1.
    loaded = [u[0] for x, u in zip(points, disp) if abs(x[0] - u[0] - 1) < 1e-7]
    if not loaded:
        raise ValueError("No points found on the loaded face")
    ux = fmean(loaded)
    sigma = fmean(row[0] for row in stress)
    print(f"Static: loaded-face mean ux = {ux:.10g} m, mean sigma11 = {sigma:.10g} MPa")
    if not math.isclose(ux, 100e6 / 200e9, rel_tol=0.01) or not math.isclose(sigma, 100, rel_tol=0.01):
        raise ValueError("Static solution is outside the 1% tolerance")


if __name__ == "__main__":
    check(Path(sys.argv[1]))
