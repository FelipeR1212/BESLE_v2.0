"""Localize discrepancies without editing VTK files, reference cases or acceptance.

The stress check only applies to the supplied zero-Poisson P0 material. The
rigid-mode check only concerns the prescribed components on the two shear cubes.
Run on the same extracted folders as acceptance.py. Requires NumPy.
"""
from argparse import ArgumentParser
from itertools import combinations
import json
from pathlib import Path
import re

import numpy as np

from audit_e945c4c.lectura import comparar, exigir, huella, normalizar, salida, tabla, vtk
from group_cases import cube
from p2_face import inspect, area_check

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1] / "BESLE_ROOT"


def p0_stiffness():
    # Material_9.dat uses engineering shear strains. The VTK uses tensor strain.
    path = ROOT / "Material/Data/Isotropic/Material_9.dat"
    matrix = np.array([line.split() for line in path.read_text().splitlines()[-6:]], dtype=float)
    matrix[:, 3:] *= 2.
    exigir(np.array_equal(matrix, 200000. * np.eye(6)), "Unexpected P0 stiffness")
    return matrix


def p0(baseline, package, out):
    old, current = (p / "runtime-edit" for p in (baseline, package))
    config = (old / "BESLE-used.nml").read_bytes()
    exigir(config == (current / "BESLE-used.nml").read_bytes(), "P0 inputs")
    nml = re.sub(r"![^\n]*", "", config.decode("ascii"))
    for k, v in {"material_coefficients_file": "'Material_9'", "mesh_file": "'Transient'",
                 "n_materials": "0", "time_steps": "200", "scale_prop_mat": "1.0000000000000000d6"}.items():
        exigir(re.findall(rf"^\s*{k}\s*=\s*(\S+)", nml, flags=re.M) == [v], k)
    mat = ROOT / "Material/Data/Isotropic/Material_9.dat"
    mesh = ROOT / "Mesh/Box/Transient.dat"
    stiffness = p0_stiffness()
    histories = [p / "modified-results" for p in (old, current)]
    names = [f"Results_{i}.vtk" for i in range(1, 201)]
    for folder in histories:
        exigir({f.name for f in folder.glob("*.vtk")} == set(names), folder)
    steps, details = [], []
    for i, name in enumerate(names, 1):
        a, b = [vtk((p / name).read_bytes(), 1440, name) for p in histories]
        report = comparar(a, b)
        s, t = a["Sigma_ij"], b["Sigma_ij"]
        predicted = [r["Epsilon_ij"] @ stiffness.T for r in (a, b)]
        limit = 1.e-9 + 1.e-6 * abs(s)
        residual_old, residual_new = s - predicted[0], t - predicted[1]
        strain_term = predicted[1] - predicted[0]
        bad = abs(t - s) > limit
        steps.append(dict(step=i, total_violations=report["excesos"], stress_violations=int(bad.sum()),
                          l2=report["L2"], max_old_residual_MPa=float(abs(residual_old).max()),
                          max_new_residual_MPa=float(abs(residual_new).max()),
                          old_residual_over_limit=int((abs(residual_old) > limit).sum()),
                          new_residual_over_limit=int((abs(residual_new) > limit).sum())))
        for j, k in zip(*np.where(bad)):
            # Signed difference = strain term + change in constitutive residual.
            details.append(dict(step=i, vtk_row_1based=int(j+1), stress_component_1based=int(k+1),
                                old_MPa=s[j,k], new_MPa=t[j,k], difference_MPa=t[j,k]-s[j,k],
                                limit_MPa=limit[j,k], strain_term_MPa=strain_term[j,k],
                                old_residual_MPa=residual_old[j,k], new_residual_MPa=residual_new[j,k],
                                old_over=bool(abs(residual_old[j,k]) > limit[j,k]),
                                new_over=bool(abs(residual_new[j,k]) > limit[j,k]),
                                strain_only_over=bool(abs(strain_term[j,k]) > limit[j,k])))
    tabla(out / "p0_steps.csv", steps)
    salida(out / "p0_stress.json", details)
    return dict(nml_sha256=huella(config), material_sha256=huella(mat.read_bytes()),
                mesh_sha256=huella(mesh.read_bytes()), checked_stresses=len(names)*s.size,
                all_violations=sum(r["total_violations"] for r in steps), stress_violations=len(details),
                max_old_MPa=max(r["max_old_residual_MPa"] for r in steps),
                max_new_MPa=max(r["max_new_residual_MPa"] for r in steps),
                old_over_in_deltas=sum(r["old_over"] for r in details),
                new_over_in_deltas=sum(r["new_over"] for r in details),
                strain_only_over_in_deltas=sum(r["strain_only_over"] for r in details))


def rigid_modes(nml):
    vertices, _, _ = cube(HERE / "cube.dat")
    vertices = np.asarray(vertices)
    lo, hi = vertices.min(axis=0), vertices.max(axis=0)
    exigir(np.array_equal(lo, np.zeros(3)) and np.array_equal(hi, np.ones(3)), "Expected unit cube")
    rows = []
    for face, (axis, side) in enumerate([(1,lo),(0,hi),(1,hi),(0,lo),(2,lo),(2,hi)], 1):
        line, = re.findall(rf"^\s*box_face_{face}\s*=\s*(.*)$", nml, flags=re.M)
        flags = [float(t.replace("d", "e")) for t in line.split(",")][1::2]
        exigir(len(flags) == 3 and set(flags) <= {0., 1.}, "Unexpected face types")
        # Translation + omega cross (point - centre). Only type 0 constrains
        # a component. The prescribed value cancels in the homogeneous system.
        for x,y,z in vertices[vertices[:,axis] == side[axis]] - (lo+hi)/2:
            block = [[1,0,0,0,z,-y], [0,1,0,-z,0,x], [0,0,1,y,-x,0]]
            rows.extend(row for row, flag in zip(block, flags) if flag == 0)
    mat = np.asarray(rows, dtype=float)
    rank = int(np.linalg.matrix_rank(mat))
    return dict(rows=len(rows), rank=rank, nullity=6-rank,
                free_z=bool(np.all(mat[:,2] == 0)), singular_values=np.linalg.svd(mat, compute_uv=False).tolist())


def shear(package, linux, out):
    result, measurements, comparisons = {}, [], []
    for case in ("static_shear", "static_shear_supported"):
        reference = (HERE / "reference" / (case+".nml")).read_text()
        result[case] = rigid_modes(reference)
        runs, centered = {}, {}
        for label in ("L4", "W4", "W2", "W8"):
            path = (linux if label[0] == "L" else package) / "reference" / ("n"+label[1]) / case
            expected = re.sub(r"mpi_processes = \d+", "mpi_processes = "+label[1], reference)
            require = "BESLE-used.nml" if label[0] == "W" else "BESLE.nml"
            exigir(normalizar((path / require).read_bytes()).decode().strip() == expected.strip(), (case,label))
            data = runs[label] = vtk((path / "Results/Results.vtk").read_bytes(), 576, "Results.vtk")
            shift = float(data["Disp"][:,2].mean())
            measurements.append(dict(case=case, run=label, mean_z_m=shift, span_z_m=np.ptp(data["Disp"][:,2]),
                                     mean_sigma12_MPa=data["Sigma_ij"][:,5].mean(),
                                     mean_epsilon12=data["Epsilon_ij"][:,5].mean()))
            # Diagnostic on copies. Neither the original field nor the gate uses this projection.
            centered[label] = {k: v.copy() for k,v in data.items()}
            for field in ("POINTS","Disp"):
                centered[label][field][:,2] -= shift
        for left,right in combinations(runs,2):
            real = comparar(runs[left], runs[right])
            diag = comparar(centered[left], centered[right])
            comparisons.append(dict(case=case, reference=left, candidate=right, original_count=real["excesos"],
                                    original_l2=real["L2"], centered_count=diag["excesos"],
                                    centered_l2=diag["L2"], stress_count=sum(real["campos"]["Sigma_ij"]["excesos"])))
    tabla(out / "shear_means.csv", measurements)
    tabla(out / "shear_pairs.csv", comparisons)
    return result


def guide(package, out):
    rows = []
    for ranks in (2,4,8):
        for case in ("P2A", "P2B"):
            path = package / "reference" / f"n{ranks}" / case / "Results/Results.vtk"
            info = inspect(path)
            x = vtk(path.read_bytes(), 576, "Results.vtk")
            deformed = x["POINTS"][:,0]
            mask = deformed >= deformed.max() - 1.e-8
            locations = np.unique(np.round((x["POINTS"] - x["Disp"])[mask], 12), axis=0)
            area = area_check(info)
            rows.append(dict(case=case, ranks=ranks, full_samples=info["samples"],
                             sampled_mean_m=info["sampled_mean_m"], guide_m=4.926e-6,
                             guide_pass=info["guide_sampled_mean_pass"], area_mean_m=info["area_mean_m"],
                             area_H8_m=area["target_m"], area_relative_error=area["relative_error"],
                             area_status=area["status"], peak_m=info["max_m"], narrow_samples=int(mask.sum()),
                             narrow_vertices=len(locations), narrow_locations_m=locations.tolist(),
                             narrow_mean_m=x["Disp"][mask,0].mean(), sha256=info["sha256"]))
    tabla(out / "p2.csv", rows)


def migration(linux, windows, out):
    """Check the old and new algorithms independently on each CI host."""
    pairs, deltas = [], []
    stiffness = p0_stiffness()
    for system, root in (("linux",linux), ("windows",windows)):
        for case in ("legacy", "half", "auto-blas"):
            before, matched, current = (root / prefix / case for prefix in ("baseline-strict","matched-strict",""))
            for name in ("Mesh/Box/Transient.dat", "Material/Data/Isotropic/Material_9.dat"):
                expected = normalizar((ROOT / name).read_bytes())
                exigir(all(normalizar((p / name).read_bytes()) == expected for p in (before,matched,current)), name)
            exigir((matched / "BESLE.nml").read_bytes() == (current / "BESLE.nml").read_bytes(), case)
            old_log, new_log = [(p / "BESLE.log").read_text(errors="replace") for p in (matched,current)]
            exigir("Stress recovery: legacy inverse" in old_log and "DRM mass " not in old_log and
                   "Stress recovery: balanced DGESV" in new_log and
                   new_log.count("DRM mass ordered solve, n=432 region=") == 10, (system,case,"methods"))
            name = "Results_1.vtk"
            original, legacy, actual = [vtk((p / "Results" / name).read_bytes(),1440,name)
                                        for p in (before,matched,current)]
            a, b = comparar(original,legacy), comparar(original,actual)
            saved = json.loads((before / "migration.json").read_text())
            exigir(b["excesos"] == saved["violations"] and b["pasa"] == (saved["status"] == "passed"),
                   (system,case,"migration result"))
            pairs.append(dict(system=system, case=case, matched_pass=a["pasa"], matched_count=a["excesos"],
                              matched_l2=a["L2"], current_pass=b["pasa"], current_count=b["excesos"],
                              current_l2=b["L2"]))
            # Each run uses its own strain. The local geometry is deformed,
            # so a doubled half-load stress is not a full-load reference.
            s0, s1 = [d["Epsilon_ij"] @ stiffness.T for d in (original,actual)]
            for field in ("POINTS", "Disp", "Sigma_ij", "Epsilon_ij", "sigma_VM"):
                x, y = original[field], actual[field]
                limit = 1.e-9 + 1.e-6 * abs(x)
                for j, c in zip(*np.where(abs(y-x) > limit)):
                    residuals = {}
                    if field == "Sigma_ij":
                        residuals = dict(old_residual_MPa=float(x[j,c]-s0[j,c]),
                                         new_residual_MPa=float(y[j,c]-s1[j,c]),
                                         strain_term_MPa=float(s1[j,c]-s0[j,c]))
                    deltas.append(dict(system=system, case=case, field=field, row=int(j)+1,
                                       component=int(c)+1, before=float(x[j,c]), after=float(y[j,c]),
                                       limit=float(limit[j,c]), delta=float(y[j,c]-x[j,c]), **residuals))
    salida(out / "migration_locations.json", deltas)
    tabla(out / "migration.csv", pairs)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    for name in ("package","baseline","linux","windows","out"):
        parser.add_argument("--"+name, required=True, type=Path)
    args = parser.parse_args()
    migration(args.linux, args.windows, args.out)
    guide(args.package, args.out)
    checks = {"P0":p0(args.baseline, args.package, args.out),
              "shear":shear(args.package, args.linux, args.out)}
    salida(args.out / "fields.json", checks)
