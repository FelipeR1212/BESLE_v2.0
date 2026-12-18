"""Check current quadrature on two nearby faces without changing the integrator."""
import json
import math
from pathlib import Path
from shutil import copyfile
from statistics import fmean
import sys

from group_cases import cube
from check_static import field


def prepare(dest):
    source = Path(__file__).parent / "config"
    for folder in ("Mesh/Custom", "Material/Data/Isotropic", "OOC", "Results"):
        (dest/folder).mkdir(parents=True)
    points, elements, normals = cube(source/"Model.dat")
    # All faces are axis-aligned. Compressing Z preserves the unit normals.
    if not all(sum(v != 0 for v in row)==1 for row in normals):
        raise ValueError("This control requires axis-aligned faces")
    plate = [(x,y,z/10.) for x,y,z in points]
    longest = max(math.dist(plate[t[j]-1],plate[t[(j+1)%3]-1]) for t in elements for j in range(3))
    if longest>4.0 or max(x[2] for x in plate)!=1.0:
        raise ValueError("Unexpected thickness or mesh")
    with (dest/"Mesh/Custom/Model.dat").open("w") as f:
        print(1,file=f)
        for rows in (plate,elements,normals):
            print(len(rows),3,file=f)
            for row in rows:
                print(*row,file=f)
        print(1,1,file=f)
        print(len(elements),file=f)
        print("end",file=f)
    copyfile(source/"Iso_nu03.dat",dest/"Material/Data/Isotropic/Iso_nu03.dat")
    nml=(source/"P1A.nml").read_text().replace("    transient = 0","    int_type = 16\n    transient = 0")
    (dest/"BESLE.nml").write_text(nml)


def measure(dest):
    t=(dest/"Results/Results.vtk").read_text().split()
    x=field(t,"POINTS",3)
    u=field(t,"Disp",3)
    s=field(t,"Sigma_ij",6)
    if len(x)!=576 or len(u)!=len(x) or len(s)!=len(x):
        raise ValueError("Missing or unexpected VTK samples")
    ux=[d[0] for p,d in zip(x,u) if abs(p[0]-d[0]-0.01)<1e-8]
    if len(ux)!=144:
        raise ValueError("Incomplete loaded face")
    result={"ux_m":fmean(ux),"sigma11_MPa":fmean(v[0] for v in s),"samples":len(ux)}
    result["ux_relative_error"]=abs(result["ux_m"]/5e-6-1)
    result["sigma11_relative_error"]=abs(result["sigma11_MPa"]/100.-1)
    (dest/"fields.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("Integration sensitivity (10 x 10 x 1 mm, int_type=16)",result)


if __name__=="__main__":
    {"prepare":prepare,"measure":measure}[sys.argv[1]](Path(sys.argv[2]))
