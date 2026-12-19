"""Audit the specified 10 mm P2 mesh. Use initial geometry and unit deformation scale."""
from collections import defaultdict
import hashlib
import json
import math
from pathlib import Path
from statistics import fmean
import sys

from check_static import field


# Independent H8 solution, 48^3 cells, fixed 10 mm cube, E=200 GPa,
# nu=0.3 and 100 MPa. Only the area integral has this reference.
AREA_REFERENCE_M = 4.8507978449682145e-6
P2_LIMIT = 0.005


def area_check(face):
    """The historic guide comparison is recorded separately, even on a pass."""
    if not face or face.get("area_mean_m") is None:
        return dict(status="missing")
    value = face["area_mean_m"]
    if not math.isfinite(value):
        return dict(status="failed", reason="Nonfinite P2 area mean")
    error = abs(value / AREA_REFERENCE_M - 1)
    valid = (face.get("triangles") == 32 and face.get("unique_vertices") == 25 and
             face.get("samples") == 144 and face.get("fixed_max_abs_m") == 0 and
             math.isclose(face.get("face_area_m2", 0), 1.e-4, rel_tol=1.e-10))
    return dict(status="passed" if valid and error <= P2_LIMIT else "failed",
                measured_m=value, target_m=AREA_REFERENCE_M, relative_error=error,
                limit=P2_LIMIT, face_and_clamp_valid=valid)


def measure_face(tokens, x, u):
    if len(x) != 576 or len(u) != 576:
        raise ValueError("Expected 576 samples from the discontinuous P2 mesh")
    initial = [tuple(a-b for a,b in zip(p,d)) for p,d in zip(x,u)]
    loaded = {i for i,p in enumerate(initial) if abs(p[0]-0.01)<1e-10}
    fixed = [d for p,d in zip(initial,u) if abs(p[0])<1e-10]
    if not all(math.isfinite(q) for a in (initial, u) for row in a for q in row):
        raise ValueError("Nonfinite P2 displacement or coordinate")
    if len(loaded) != 144 or len(fixed) != 144:
        raise ValueError("Incorrect P2 geometry or VTK displacement scale")
    unique = defaultdict(list)
    for i in sorted(loaded):
        unique[tuple(round(a,12) for a in initial[i])].append(u[i][0])
    idx = tokens.index("CELLS")
    if tokens[idx+1:idx+3] != ["192","768"] or len(unique) != 25:
        raise ValueError("Expected the unmodified 192-triangle mesh and 25 loaded vertices")
    cells = [list(map(int, tokens[j:j+4])) for j in range(idx+3,idx+771,4)]
    if any(c[0]!=3 for c in cells) or sorted(i for c in cells for i in c[1:]) != list(range(576)):
        raise ValueError("Wrong P2 face connectivity")
    integrals, areas = [], []
    for _,i,j,k in cells:
        if {i,j,k} <= loaded:
            a,b,c = (initial[v] for v in (i,j,k))
            area = 0.5*abs((b[1]-a[1])*(c[2]-a[2])-(c[1]-a[1])*(b[2]-a[2]))
            areas.append(area)
            integrals.append(area*fmean(u[v][0] for v in (i,j,k)))
    total = math.fsum(areas)
    if len(areas)!=32 or min(areas)<=0 or not math.isclose(total,1e-4,rel_tol=1e-10):
        raise ValueError("Incorrect P2 face area or triangle count")
    values = [u[i][0] for i in sorted(loaded)]
    peak = max(values)
    gap = max(p[0] for p in x)
    # A sweep of all distinct subsets reachable by narrowing a deformed-X mask.
    selections = []
    ranked = sorted((gap-x[i][0],i) for i in loaded)
    for n,(delta,i) in enumerate(ranked,1):
        if n<len(ranked) and ranked[n][0]==delta:
            continue
        sample = [u[j][0] for _,j in ranked[:n]]
        selections.append(dict(samples=n, max_gap_m=delta, mean_m=fmean(sample)))
    mean = fmean(values)
    return dict(samples=len(values), unique_vertices=len(unique), triangles=len(areas),
                face_area_m2=total, sampled_mean_m=mean,
                mean_of_vertex_means_m=fmean(fmean(v) for v in unique.values()),
                area_mean_m=math.fsum(integrals)/total, max_m=peak,
                peak_vertices_m=[key for key,v in unique.items() if abs(max(v)-peak)<1e-16],
                fixed_max_abs_m=max(abs(z) for d in fixed for z in d),
                deformed_x_subsets=selections,
                guide_sampled_mean_pass=abs(mean/4.926e-6-1)<=0.005)


def inspect(file):
    tokens=file.read_text().split()
    result=measure_face(tokens, field(tokens,"POINTS",3), field(tokens,"Disp",3))
    result["sha256"]=hashlib.sha256(file.read_bytes()).hexdigest()
    return result


if __name__ == "__main__":
    if len(sys.argv)<2:
        sys.exit("Usage: python p2_face.py Results.vtk [more P2 files...]")
    print(json.dumps({f:inspect(Path(f)) for f in sys.argv[1:]}, indent=2, allow_nan=False))
