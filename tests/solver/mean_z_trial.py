"""Four-rank controls and 2/4/8-rank mean-Z runs on a separate validation branch.

Run from the root after a normal build, without editing Fortran at run time.
Use a new validation/lab directory for each platform. The installed candidate
and its original acceptance checks are separate.
"""
from pathlib import Path
import os
import re
import shutil
import subprocess

from group_cases import cube
from regression import inputs, metrics, verify_datum
from runtime_inventory import identity, inventory

FREE = "static_shear"
SUPPORTED = FREE+"_supported"
OPTION = "BESLE_STATIC_DATUM"
RANKS = (2, 4, 8)
REJECT = {"supported": "Z displacement already prescribed",
          "loaded": "nonzero Z traction",
          "rotation": "additional free rigid mode",
          "unknown": "invalid option",
          "multiple": "requires a single solve"}
MATERIAL = "Material/Data/Isotropic/Material_7.dat"


def write_cube(path, points, cells, normals):
    with path.open("w") as f:
        print(1, file=f)
        for block in (points, cells, normals):
            print(len(block), 3, file=f)
            for row in block:
                print(*row, file=f)
        print("1 1", len(cells), "end", sep="\n", file=f)


def reverse_winding(path):
    """Reverse each local triangle, preserving vertices and prescribed normals."""
    points, cells, normals = cube(path)
    write_cube(path, points, [(b, a, c) for a, b, c in cells], normals)


def mirror_z(path):
    """Control only. Reflect the lower half, keeping the original 98 vertices."""
    points, cells, normals = cube(path)
    lookup = {p: i for i, p in enumerate(points, 1)}
    reflected = {i: lookup[x, y, 1-z] for (x, y, z), i in lookup.items()}
    rows = []
    for cell, normal in zip(cells, normals):
        if all(points[i-1][2] <= .5 for i in cell):
            rows.append((cell, normal))
            rows.append((tuple(reflected[i] for i in cell), (*normal[:2], -normal[2])))
    if len(rows) != 192 or len({tuple(sorted(c)) for c, _ in rows}) != 192:
        raise ValueError("expected 96 distinct reflected pairs")
    order = list(dict.fromkeys(normals))
    rows.sort(key=lambda pair: order.index(pair[1]))
    faces, directions = zip(*rows)
    if list(directions) != normals:
        raise ValueError("changed face assignment")
    write_cube(path, points, faces, directions)


def refined(path):
    """Split every original triangle into four using shared edge midpoints."""
    points, cells, normals = cube(path)
    midpoints = {}
    def mid(i, j):
        key = tuple(sorted((i, j)))
        if key not in midpoints:
            points.append(tuple((x+y)/2 for x, y in zip(points[i-1], points[j-1])))
            midpoints[key] = len(points)
        return midpoints[key]
    faces, directions = [], []
    for (a, b, c), v in zip(cells, normals):
        ab, bc, ca = mid(a, b), mid(b, c), mid(c, a)
        faces.extend([(a, ab, ca), (ab, b, bc), (ca, bc, c), (ab, bc, ca)])
        directions.extend([v]*4)
    if (len(points), len(midpoints), len(faces), len(directions)) != (386, 288, 768, 768):
        raise ValueError("unexpected cube topology")
    write_cube(path, points, faces, directions)


def change(text, label):
    if label in ("negative", "half"):
        if text.count("1.d-3,0.d0") != 1:
            raise ValueError("unexpected imposed displacement")
        return text.replace("1.d-3,0.d0", ("-1.d-3" if label == "negative" else "5.d-4")+",0.d0")
    if label == "loaded":
        return re.sub(r"box_face_6 = .*", "box_face_6 = 0.,1.,0.,1.,1.d6,1.", text)
    if label == "multiple":
        return text.replace("static_steps = 1", "static_steps = 2")
    if label == "rotation":
        # Only X is prescribed. Translation in Y and rotation about X are also free.
        text = re.sub(r"box_face_[234] = .*", lambda m: m[0][:10]+" = 0.,1.,0.,1.,0.,1.", text)
        return re.sub(r"box_face_1 = .*", "box_face_1 = 0.,0.,0.,1.,0.,1.", text)
    return text


def run():
    from phase4 import ENV, ROOT, exe, mpi, monitor, out, write
    out.mkdir(parents=True)
    write(out/"host.json", inventory(exe, os.name == "nt"))
    shutil.copyfile("build/compile_commands.json", out/"build.json")
    report = {}
    probe = ROOT/"build/bin"/("solver-probe.exe" if os.name == "nt" else "solver-probe")
    control = out/"probe"
    control.mkdir()
    with (control/"normal.log").open("wb") as stream:
        subprocess.run([mpi, "-n", "2", probe, "normal"], cwd=control, env=ENV,
                       stdout=stream, stderr=subprocess.STDOUT, check=True, timeout=160)
    if "PASS: tilted face, both windings" not in (control/"normal.log").read_text(errors="replace"):
        raise ValueError("normal control")
    write(control/"binary.json", identity(probe))

    reject = {**REJECT, "transient": "requires one static increment",
              "multireg": "requires one static increment", "truncated": "invalid option",
              "auto_loaded": REJECT["loaded"], "auto_rotation": REJECT["rotation"]}

    def launch(label, case=FREE, rank=4, datum=None):
        tag = f"{label}-n{rank}"
        folder = out/tag
        for name in ("Results", "OOC", "Mesh/Box", "Material/Data/Isotropic"):
            (folder/name).mkdir(parents=True)
        shutil.copyfile(ROOT/"BESLE_ROOT"/MATERIAL, folder/MATERIAL)
        if case in ("transient3", "multireg_tension"):
            files = (["Mesh/Box/Transient.dat", MATERIAL.replace("_7", "_9")]
                     if case == "transient3" else ["Mesh/Box/Input_data.dat"])
            for f in files:
                shutil.copyfile(ROOT/"BESLE_ROOT"/f, folder/f)
        inputs(folder, case, rank)
        if label == "refined":
            refined(folder/"Mesh/Custom/Model.dat")
        if label == "fine_shear":
            refined(folder/"Mesh/Tests/cube.dat")
        if label == "mirror":
            mirror_z(folder/"Mesh/Tests/cube.dat")
        if label in ("reverse_shear", "reverse_P2"):
            reverse_winding(folder/("Mesh/Tests/cube.dat" if case == FREE else "Mesh/Custom/Model.dat"))
        cfg = folder/"BESLE.nml"
        text = change(cfg.read_text(), label.removeprefix("auto_"))
        if text != cfg.read_text():
            cfg.write_text(text)
        env = ENV.copy()
        env.pop(OPTION, None)
        env["OPENBLAS_CORETYPE"] = "Sandybridge"
        if datum:
            env[OPTION] = datum
        print("Starting", tag, datum, flush=True)
        info = monitor([mpi, "-n", str(rank), exe], folder, env, folder, exe, 420)
        log = (folder/"BESLE.log").read_text(errors="replace")
        files = list((folder/"Results").glob("*.vtk"))
        row = dict(source=case, datum=datum, ranks=rank, status=info["exit"],
                   seconds=info["seconds"], config=identity(cfg), log=identity(folder/"BESLE.log"),
                   outputs=[identity(p) for p in files])
        report[tag] = row
        write(out/"runs.json", report)
        if "timeout" in info:
            raise ValueError("timeout "+tag)
        if label in reject:
            if (info["exit"] == 0 or "BESLE DATUM ERROR: "+reject[label] not in log or
                    "TOTAL PROCESSING TIME" in log or files):
                raise ValueError("invalid rejection "+tag)
            return
        if (info["exit"] or "MUMPS ERROR" in log or "TOTAL PROCESSING TIME" not in log or
                "Core: Sandybridge" not in log or len(files) != (3 if case == "transient3" else 1) or
                f"Active MPI processes: {rank}" not in (folder/"Results/run_parameters.txt").read_text()):
            raise ValueError("incomplete run "+tag)
        if label not in ("negative", "half", "refined"):
            row["metrics"] = metrics(case, folder, rank, False)
        active = case == FREE and datum != "legacy"
        if label in ("negative", "half"):
            from check_static import field
            from statistics import fmean
            tokens = files[0].read_text().split()
            scale = -1 if label == "negative" else .5
            row["metrics"] = {"mean_uz_m": fmean(v[2] for v in field(tokens, "Disp", 3))}
            for field_name, target in (("Sigma_ij", 210/2.6), ("Epsilon_ij", .0005)):
                value = fmean(v[5] for v in field(tokens, field_name, 6))
                if not abs(value/(target*scale)-1) < .01:
                    raise ValueError(tag+" shear scaling")
        verify_datum(log, row.get("metrics", {}), (datum or "auto") if active else None)
        if datum == "legacy" and "legacy static solve requested" not in log:
            raise ValueError("missing historical control")
        write(out/"runs.json", report)

    for rank in RANKS:
        launch("mean", rank=rank)
        launch("roller", SUPPORTED, rank, None)
    launch("native", datum="legacy")
    launch("forced", datum="mean-z")
    launch("explicit", datum="auto")
    launch("auto_rotation")
    launch("auto_loaded")
    launch("transient", "transient3", datum="mean-z")
    launch("multireg", "multireg_tension", datum="mean-z")
    launch("truncated", datum="mean-z"+" "*30+"x")
    launch("tension", "static_tension", datum=None)
    launch("negative")
    launch("half")
    for key in REJECT:
        launch(key, SUPPORTED if key == "supported" else FREE,
               datum="invalid" if key == "unknown" else "mean-z")
    for case in ("P2A", "P2B"):
        for rank in RANKS:
            launch(case, case, rank, None)
    for case in ("P1A", "P1B", "static_tension_disp", "static_noflags", "static_qs_nosteps",
                 "inverted", "cavity_tension", "multireg_tension", "transient3"):
        launch(case, case, datum=None)
    launch("refined", "P2A", datum=None)

    # Sensitivity studies run last and never replace any original fixture.
    # Keep a descriptive folder name and require P2 face metrics by case.
    launch("reverse_P2", "P2A", datum=None)
    launch("reverse_shear")
    launch("mirror")
    launch("fine_shear")


if __name__ == "__main__":
    run()
