"""Small, two-increment problems with element groups and a material map."""
from pathlib import Path
from shutil import copyfile
import sys


def cube(path):
    with path.open() as f:
        if int(next(f)) != 1:
            raise ValueError("Expected one region")

        def block(convert):
            n = int(next(f).split()[0])
            return [tuple(map(convert, next(f).split())) for _ in range(n)]

        return block(float), block(int), block(float)


def build(folder, regions):
    data = Path(__file__).parent / "config"
    for subdir in ("Mesh", "Material/Test", "Groups", "Results", "OOC"):
        (folder / subdir).mkdir(parents=True)
    vertices, triangles, normals = cube(data / "Model.dat")
    # Reflect the cube across its loaded face. Keep the interface triangulation
    # and reverse the winding on the copy to maintain outward normals.
    width = max(v[0] for v in vertices)
    per_region = len(triangles)
    if regions == 2:
        offset = len(vertices)
        vertices += [(2 * width - x, y, z) for x, y, z in vertices]
        triangles += [(i + offset, k + offset, j + offset) for i, j, k in triangles]
        normals += [(-x, y, z) for x, y, z in normals]
    with (folder / "Mesh/Model.dat").open("w") as f:
        print(regions, file=f)
        for rows in (vertices, triangles, normals):
            print(len(rows), 3, file=f)
            for row in rows:
                print(*row, file=f)
        print(regions, 1, file=f)
        for _ in range(regions):
            print(per_region, file=f)

    for group, x, flag in ((1, 0, 0), (2, regions * width, 1)):
        ids = [n for n, tri in enumerate(triangles, 1)
               if all(vertices[i - 1][0] == x for i in tri)]
        if not ids:
            raise ValueError("Missing end face")
        with (folder / f"Groups/BCs_{group}.dat").open("w") as f:
            for i in [len(ids)] + ids:
                print(f"{i:10d}", file=f)
            print(f"{flag:10d}" * 3, file=f)
            for traction in (50e6, 100e6):
                print(f"{traction * flag:27.15f}{0:27.15f}{0:27.15f}", file=f)

    db = folder / "Material/Test"
    (db / "List_Mat.dat").write_text("".join(f"{i}\n" for i in range(regions)))
    copyfile(data / "Iso_nu03.dat", db / "Mat_0.dat")
    if regions == 2:
        copyfile("BESLE_ROOT/Material/Data/Isotropic/Material_7.dat", db / "Mat_1.dat")
    # Empty single-file setting and deliberately inconsistent face load. Groups
    # must supply the load and the sole source of coefficients must be the map.
    (folder / "BESLE.nml").write_text(f"""&BESLE_CONFIG
    mesh_file = 'Model'
    fileplace_mesh = 'Mesh'
    scale_size_1 = 1.d-3
    n_materials = {regions}
    material_coefficients_file = ''
    material_coefficients_database = 'Test'
    fileplace_material = 'Material'
    quasi_static = 1
    static_steps = 2
    bc_groups = 2
    fileplace_BCs = 'Groups'
    box_face_2 = 0.d0,1.d0, 0.d0,1.d0, 0.d0,1.d0
/
""")


if __name__ == "__main__":
    for count in (1, 2):
        build(Path(sys.argv[1]) / f"groups{count}", count)
