"""Read a P2 cube VTK without changing it. Run with --help for input assumptions."""
import argparse
from collections import Counter
from hashlib import sha256
import json
import math
from pathlib import Path
from statistics import fmean

from acceptance import guide
from check_static import field
from group_cases import cube
from p2_face import area_check, measure_face

FIXTURE = Path(__file__).resolve().parent / "config/Model.dat"
FIELDS = dict(POINTS=3, Disp=3, Sigma_ij=6, Epsilon_ij=6, sigma_VM=1)
TARGET_UM = guide(0.)["target_m"] * 1.e6


def vertex(x):
    return tuple(round(a, 12) for a in x)


def geometry(points, cells):
    # Vertex sets over the 192 triangles must match even when the local order differs.
    return Counter(tuple(sorted(vertex(points[j]) for j in cell)) for cell in cells)


def read_fields(raw):
    tokens = raw.decode("ascii").split()
    if any(tokens.count(key) != 1 for key in (*FIELDS, "CELLS", "CELL_TYPES", "POINT_DATA")):
        raise ValueError("Missing or duplicate P2 field")
    values = {k: field(tokens, k, w) for k, w in FIELDS.items()}
    if any(len(v) != 576 for v in values.values()):
        raise ValueError("Expected 576 P2 field entries")
    idx = tokens.index("CELLS")
    if tokens[idx+1:idx+3] != ["192", "768"]:
        raise ValueError("Unexpected P2 topology")
    connectivity = tokens[idx+3:tokens.index("CELL_TYPES")]
    if len(connectivity) != 768 or any(i != "3" for i in connectivity[::4]):
        raise ValueError("Expected 192 triangles")
    if tokens[tokens.index("CELL_TYPES")+1:tokens.index("POINT_DATA")] != ["192"] + ["5"]*192:
        raise ValueError("Unexpected cell types")
    if tokens[tokens.index("POINT_DATA")+1] != "576":
        raise ValueError("Unexpected point data count")
    cells = [tuple(map(int, connectivity[j+1:j+4])) for j in range(0, 768, 4)]
    if sorted(i for tri in cells for i in tri) != list(range(576)):
        raise ValueError("Unexpected discontinuous connectivity")
    return tokens, values, cells


def sample(raw):
    tokens, values, cells = read_fields(raw)
    x, u = values["POINTS"], values["Disp"]
    reference = [vertex(a-b for a, b in zip(p, v)) for p, v in zip(x, u)]
    p, c, _ = cube(FIXTURE)
    points = [tuple(a*.001 for a in r) for r in p]
    if geometry(reference, cells) != geometry(points, [tuple(i-1 for i in r) for r in c]):
        raise ValueError("Expected original P2 mesh in metres at unit plotting scale")
    info = measure_face(tokens, x, u)
    ids = [i for i, v in enumerate(reference) if v[0] == .01]
    dx = [x[i][0] for i in ids]
    xm = max(p[0] for p in x)
    if max(dx) != xm or len(ids) != info["samples"]:
        raise ValueError("Unexpected P2 face or scale")
    bands = {}
    for power in (6, 7, 8, 9):
        width = 10.**(-power)
        group = [i for i, p in enumerate(x) if abs(p[0]-xm) < width]
        loc = sorted({reference[i] for i in group})
        bands[f"1e-{power}"] = dict(rows=len(group), vertices=len(loc), full_face=group == ids,
                                    mean_um=fmean(u[i][0] for i in group)*1.e6, xyz_m=loc)
    subsets = info["deformed_x_subsets"]
    rounded = [s["samples"] for s in subsets if round(s["mean_m"]*1.e6, 3) == round(TARGET_UM, 3)]
    next_gap = next((s["max_gap_m"] for s in subsets if s["max_gap_m"] > 0.), None)
    historical = guide(info["sampled_mean_m"])
    if (historical["status"] == "passed") != info["guide_sampled_mean_pass"]:
        raise ValueError("Guide checks disagree")
    return dict(sha256=sha256(raw).hexdigest(), face_rows=len(ids), vertices=info["unique_vertices"],
                area_triangles=info["triangles"], sample_um=info["sampled_mean_m"]*1.e6,
                vertex_um=info["mean_of_vertex_means_m"]*1.e6, area_um=info["area_mean_m"]*1.e6,
                maximum_um=info["max_m"]*1.e6, maximum_at_m=info["peak_vertices_m"],
                clamp_max_m=info["fixed_max_abs_m"], historical_mean=historical, area=area_check(info),
                deformed_windows_m=bands, positive_gap_m=next_gap, deformed_span_m=max(dx)-min(dx),
                subset_sizes_rounding_to_target=rounded)


def main():
    parser = argparse.ArgumentParser(description=(
        "Measure the original P2 fixture with unit plotting scale and SI coordinates. "
        "The exit code is 1 if any historical face mean fails. The peak is diagnostic only."))
    parser.add_argument("vtk", type=Path, nargs="+")
    args = parser.parse_args()
    results = [{"name": file.name, **sample(file.read_bytes())} for file in args.vtk]
    print(json.dumps(results, indent=2, allow_nan=False))
    return int(any(r["historical_mean"]["status"] != "passed" for r in results))


if __name__ == "__main__":
    raise SystemExit(main())
