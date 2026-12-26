"""Independently read the four-rank single-region captures (Python 3.12 + NumPy).

Run from the source tree with the two unmodified GitHub artifacts:
  python tests/solver/shear_audit.py shear-linux.zip shear-windows.zip new-output

No solution is used as a substitute for the installed-package acceptance run.
The diagnostic solutions use a bordered system. Their residual against the
original b, the projected residual and the displacement datum are separate.
"""
from argparse import ArgumentParser
import io
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from numpy.linalg import norm

from audit_e945c4c.lectura import comparar, exigir, fichero, huella, normalizar, salida, tabla, vtk
from group_cases import cube
from p2_face import AREA_REFERENCE_M
from shear_probe import CASES, FREE, GAUGES, N, matrix

ROOT = Path(__file__).resolve().parent
REV = "5ea398bd4a39ffdc7f1a4e52dec8dfb35d2f697c"
ARTIFACT = {"linux": "e5ad855cf6d09774ed08a78dcbc5ecacb674761366c7b2471608f20f2638b3f6",
            "windows": "355cdc43de2bce2e1685f2afdbeb1c6f8c1c65917bf2156acb89f2fb84538198"}
# Int_points.f90, Matrix_G. Each collocation point is inset from its vertex.
L = (1-3*.155)*np.eye(3) + .155
NORMALS = np.array([[0, -1, 0], [1, 0, 0], [0, 1, 0],
                    [-1, 0, 0], [0, 0, -1], [0, 0, 1]])
SHEAR_MPA = 210 / 2.6
ALL = CASES + GAUGES


def vectors(raw):
    arr = np.frombuffer(raw, dtype="<f8")
    exigir(arr.size == 8*N+192*19 and np.isfinite(arr).all(), "single-step vector layout")
    b, bc, x, d, t, s, e = np.split(arr, N + np.r_[0, 192*19 + N*np.array([0, 1, 2, 3, 5])])
    bc = bc.reshape((192, 19), order="F")
    flags, values = bc[:, 1::2].reshape(-1, 3), bc[:, 2::2].reshape(-1, 3)
    exigir(np.isin(flags, (0, 1)).all(), "BC flag")
    d, t, s, e = [v.reshape((576, -1), order="F") for v in (d, t, s, e)]
    solution = x.reshape(-1, 3)
    exigir(np.array_equal(np.where(flags, solution, values), d) and
           np.array_equal(np.where(flags, values, solution), t), "x/BC/response mismatch")
    return b, bc, x, d, t, s/1.e6, e


def mesh(case, bc):
    p2 = case.startswith("P2")
    src = "config/Model.dat" if p2 else "cube.dat"
    points, elements, normals = cube(ROOT/src)
    ids = np.asarray(elements).ravel()-1
    xyz = np.asarray(points)[ids]*(.001 if p2 else 1.)
    faces = bc[:, 0].astype(int)
    exigir(np.array_equal(np.sort(bc[:, 0]), np.repeat(np.arange(1, 7), 32)) and
           np.array_equal(NORMALS[faces-1], normals), "face orientation")
    for face in range(1, 7):
        expect = np.array([1., 0., 1., 0., 1., 0.])
        if p2:
            if face == 2:
                expect[1] = 1.e8
            if face == 4:
                expect[:] = 0.
        else:
            if face <= 4:
                expect[2] = 0.
            if face in (1, 3):
                expect[:2] = (0., .001 if face == 3 else 0.)
            if face == 5 and case == CASES[1]:
                expect[4] = 0.
        exigir(np.all(bc[faces == face, 1:] == np.tile(expect, 3)), (case, face))
    return ids, xyz


def interpolate(ids, bc, d, s, e):
    """Reconstruct the nodal output from the discontinuous elements."""
    f = np.column_stack((d, s, e))
    geo = (np.linalg.inv(L) @ f.reshape(192, 3, -1)).reshape(f.shape)
    glued = geo.copy()
    flags = bc[:, 1::2].reshape(-1, 3)
    values = bc[:, 2::2].reshape(-1, 3)
    for vertex in np.unique(ids):
        rows = np.flatnonzero(ids == vertex)
        means = geo[rows].mean(axis=0)
        for j in range(3):
            fixed = rows[flags[rows, j] == 0]
            if len(fixed):
                exigir(np.ptp(values[fixed, j]) == 0, "inconsistent prescribed displacement")
                means[j] = values[fixed[0], j]
        glued[rows] = means
    return geo, glued


def face_data(d, geo, fields, faces, ids, xyz):
    tris = xyz.reshape(192, 3, 3)
    areas = norm(np.cross(tris[:, 1]-tris[:, 0], tris[:, 2]-tris[:, 0]), axis=1)/2
    ux = fields["Disp"][:, 0]
    on_face = np.isclose(xyz[:, 0], .01, atol=1e-10, rtol=0)
    fixed = xyz[:, 0] == 0.
    loaded = faces == 2
    mask = np.repeat(loaded, 3)
    exigir(np.array_equal(on_face.reshape(-1, 3).all(axis=1), loaded) and
           np.isclose(areas[loaded].sum(), .0001, rtol=1e-12, atol=0.) and
           (mask.sum(), on_face.sum(), len(set(ids[on_face]))) == (96, 144, 25), "P2 face")
    clamp = abs(fields["Disp"][fixed]).max()
    exigir(fixed.sum() == 144 and clamp == 0., "clamp")
    perimeter = on_face & ~mask
    integral = np.average(ux.reshape(-1, 3)[loaded].mean(axis=1), weights=areas[loaded])
    peak = on_face & (abs(ux-ux[on_face].max()) <= 1e-16)
    return dict(collocation_96_m=d[mask, 0].mean(), extrapolated_96_m=geo[mask, 0].mean(),
                glued_96_m=integral, other_faces_48_m=ux[perimeter].mean(),
                sampled_144_m=ux[on_face].mean(), peak_m=ux[on_face].max(),
                peak_vertices=len(set(ids[peak])), peak_rows=int(peak.sum()), fixed_max_m=clamp,
                guide_relative=abs(ux[on_face].mean()/4.926e-6-1),
                internal_area_relative=abs(integral/AREA_REFERENCE_M-1))


def residual(a, x, b):
    # The free fixture involves large cancellations. Retain the host precision
    # in the run metadata. Extended precision is platform dependent.
    return np.asarray(a.astype(np.longdouble) @ x.astype(np.longdouble) - b, dtype=float)


def spectrum(a, b, free):
    scale = abs(a).max(axis=0)
    scaled = a/scale
    if free:
        u, sv, vt = np.linalg.svd(scaled, full_matrices=False)
    else:
        sv = np.linalg.svd(scaled, compute_uv=False)
    cutoff = sv[0]*len(a)*np.finfo(float).eps
    data = dict(max_s=sv[0], min_s=sv[-1], next_s=sv[-2], cutoff=cutoff,
                numerical_rank=int(np.count_nonzero(sv > cutoff)),
                z_alignment=None, scaled_translation_residual=None, left_defect=None)
    if not free:
        return data, None
    z = np.zeros(len(b))
    z[2::3] = 1.
    q = z*scale / norm(z*scale)
    left = u[:, -1]
    data.update(z_alignment=abs(vt[-1]@q), scaled_translation_residual=norm(scaled@q)/sv[0],
                left_defect=abs(left@b)/norm(b))
    return data, left


def solve_stats(a, b, x, left, case, bc, xyz, d):
    r = residual(a, x, b)
    row = dict(rhs_relative=norm(r)/norm(b),
               backward_inf=norm(r, np.inf)/(norm(a, np.inf)*norm(x, np.inf)+norm(b, np.inf)),
               projected_relative=None, datum_m=None, affine_relative=None,
               affine_max_ux_error_m=None, affine_max_uy_error_m=None)
    if left is not None:
        row["projected_relative"] = norm(r+left*(left@b))/norm(b)
    if case in GAUGES:
        row["datum_m"] = d[:, 2].mean() if case == GAUGES[0] else d[0, 2]
        exigir(abs(row["datum_m"]) < 1e-15 and row["projected_relative"] < 1e-11,
               "diagnostic system residual or datum")
    if not case.startswith("P2"):
        pts = (L @ xyz.reshape(192, 3, 3)).reshape(-1, 3)
        u = np.zeros_like(pts)
        u[:, 0] = .001*pts[:, 1]
        normals = np.repeat(NORMALS[bc[:, 0].astype(int)-1], 3, axis=0)
        stress = np.array([[0., SHEAR_MPA, 0.], [SHEAR_MPA, 0., 0.], [0., 0., 0.]])*1.e6
        exact = np.where(bc[:, 1::2].reshape(-1, 3), u, normals@stress)
        row.update(affine_relative=norm(residual(a, exact.ravel(), b))/norm(b),
                   affine_max_ux_error_m=abs(u[:, 0]-d[:, 0]).max(),
                   affine_max_uy_error_m=abs(d[:, 1]).max())
    return row


def fields_row(os, case, f, d, t, s, e, bc, xyz, ids):
    geo, glued = interpolate(ids, bc, d, s, e)
    raw = np.column_stack((f["Disp"], f["Sigma_ij"], f["Epsilon_ij"]))
    err = abs(raw-glued)
    exigir(np.all(err <= 1e-12 + 1e-13*abs(raw)) and
           abs(f["POINTS"]-f["Disp"]-xyz).max() < 1e-12, (os, case, "field reconstruction"))
    shear, eps = raw[:, 8].mean(), raw[:, 14].mean()
    return geo, dict(platform=os, case=case, native=case in CASES,
                     rebuild_disp_max_m=err[:, :3].max(), rebuild_sigma_max_MPa=err[:, 3:9].max(),
                     rebuild_strain_max=err[:, 9:].max(), mean_z_m=d[:, 2].mean(), span_z_m=np.ptp(d[:, 2]),
                     mean_s12_MPa=shear, mean_e12=eps, top_tx_MPa=t[np.repeat(bc[:, 0]==3, 3), 0].mean()/1e6,
                     shear_error_pct=100*abs(shear/SHEAR_MPA-1) if not case.startswith("P2") else None,
                     strain_error_pct=100*abs(eps/.0005-1) if not case.startswith("P2") else None)


def inspect(os, z, rows):
    report = json.loads(z.read("report.json"))
    host = json.loads(z.read("host.json"))
    exigir(host["commit"] == REV and host["system"].lower().startswith(os) and set(report) == set(ALL)
           and len(set(z.namelist())) == len(z.namelist()), "capture identity")
    systems, results, spectra = {}, {}, {}
    for case in ALL:
        native = case in CASES
        base = case if native else FREE
        item = report[case]
        exigir(item["native"] is native and item["fields"]["ranks"] == 4, (os, case))
        folder = case+"/"

        def read(name, key):
            data = z.read(folder+name)
            exigir(huella(data) == item[key]["sha256"], (case, name))
            return data

        config = read("BESLE.nml", "config")
        ref = ("config/" if case.startswith("P2") else "reference/")+base+".nml"
        expected = normalizar((ROOT/ref).read_bytes()).replace(b"mpi_processes = 2", b"mpi_processes = 4")
        exigir(normalizar(config) == expected, ref)
        text = z.read(folder+"BESLE.log")
        exigir(b"TOTAL PROCESSING TIME" in text and b"MUMPS ERROR" not in text and
               (b"TEST ONLY: external vector" in text) != native, "trace mode")
        b, bc, x, d, t, s, e = vectors(read("vectors.bin", "vectors"))
        if native:
            label = item["stored_in"]
            exigir(label in CASES and report[label]["matrix"] == item["matrix"], "matrix reference")
            if label not in systems:
                buf = z.read(label+"/matrix.bin")
                exigir(huella(buf) == item["matrix"]["sha256"], "matrix digest")
                a = matrix(buf)
                stats, left = spectrum(a, b, case == FREE)
                spectra[label] = (stats, left)
                systems[label] = (a, b, bc)
            rows["spectra"].append(dict(platform=os, case=case, **spectra[label][0]))
        else:
            label = FREE
            exigir(np.array_equal(np.frombuffer(z.read(folder+"diagnostic.bin"), "<f8"), x),
                   "diagnostic replay")
        a, b0, bc0 = systems[label]
        exigir(np.array_equal(b, b0) and np.array_equal(bc, bc0), "unexpected RHS or BC")
        ids, xyz = mesh(case, bc)
        stats = solve_stats(a, b, x, spectra[label][1], case, bc, xyz, d)
        rows["residuals"].append(dict(platform=os, case=case, **stats))
        f = vtk(read("Results/Results.vtk", "vtk"), 576, "Results.vtk")
        geo, sample = fields_row(os, case, f, d, t, s, e, bc, xyz, ids)
        rows["fields"].append(sample)
        if case.startswith("P2"):
            face = face_data(d, geo, f, bc[:, 0], ids, xyz)
            rows["p2"].append(dict(platform=os, case=case, **face))
        results[case] = f
    return results, systems


def pair(label, case, l, r):
    c = comparar(l, r)
    delta = r["Disp"]-l["Disp"]
    offset = delta[:, 2].mean()
    delta[:, 2] -= offset
    return dict(comparison=label, case=case, raw_vtk_pass=c["pasa"], raw_excess=c["excesos"],
                raw_l2=c["L2"], offset_m=offset, centered_disp_max_m=abs(delta).max(),
                max_stress_MPa=c["campos"]["Sigma_ij"]["max_abs"],
                excess_stress=sum(c["campos"]["Sigma_ij"]["excesos"]),
                max_strain=c["campos"]["Epsilon_ij"]["max_abs"],
                excess_strain=sum(c["campos"]["Epsilon_ij"]["excesos"]))


def compare_native(path, data):
    """Keep the controlled capture separate from each original four-rank run."""
    from candidate_exceptions import VOLUMES, WIN, LIN, PKG
    exigir(fichero(path) == VOLUMES["candidate"], "unknown candidate")
    rows = []
    with ZipFile(path) as outer:
        for os, name, prefix in (("linux", LIN, ""), ("windows", WIN, PKG)):
            with ZipFile(io.BytesIO(outer.read("data/"+name))) as baseline:
                for case in CASES:
                    folder = prefix+"reference/n4/"+case+"/"
                    config = normalizar(baseline.read(folder+"BESLE.nml"))
                    ref = ("config/" if case.startswith("P2") else "reference/")+case+".nml"
                    template = normalizar((ROOT/ref).read_bytes())
                    exigir(config == template.replace(b"mpi_processes = 2", b"mpi_processes = 4"),
                           (case, "baseline configuration"))
                    raw = baseline.read(folder+"Results/Results.vtk")
                    fields = vtk(raw, 576, "Results.vtk")
                    row = pair(os+" baseline vs capture", case, fields, data[os][case])
                    rows.append(dict(archive=name, baseline_sha256=huella(raw), **row))
    return rows


def run(linux, windows, out, candidate=None):
    rows = {key: [] for key in ("spectra", "residuals", "fields", "p2", "pairs", "assembly")}
    data, inputs = {}, {}
    for os, path in (("linux", linux), ("windows", windows)):
        exigir(fichero(path) == ARTIFACT[os], "unrecognized artifact "+os)
        with ZipFile(path) as z:
            data[os], inputs[os] = inspect(os, z, rows)
    for case in ALL:
        rows["pairs"].append(pair("Linux vs Windows", case, data["linux"][case], data["windows"][case]))
    for os, fields in data.items():
        for l, r in ((FREE, "mean_z"), GAUGES, ("P2A", "P2B")):
            rows["pairs"].append(pair(os, l+" vs "+r, fields[l], fields[r]))
    for case in inputs["linux"]:
        (a, b, bc), (w, y, wc) = (inputs[k][case] for k in ("linux", "windows"))
        exigir(np.array_equal(bc, wc), "BC platform mismatch")
        rows["assembly"].append(dict(case=case, matrix_relative=norm(a-w)/norm(a),
                                     rhs_relative=norm(b-y)/norm(b), max_abs_A=abs(a-w).max()))
    if candidate is not None:
        rows["baseline"] = compare_native(candidate, data)
    out.mkdir(parents=True)
    for key, records in rows.items():
        tabla(out/(key+".csv"), records)
    salida(out/"scope.json", dict(revision=REV, artifacts=ARTIFACT, mpi=4, numpy=np.__version__,
           extended_mantissa_bits=int(np.finfo(np.longdouble).nmant)+1, native=CASES,
           bordered=GAUGES, baseline_compared=candidate is not None, acceptance_changed=False,
           scale="A divided by column max abs",
           diagnostic="Both bordered systems project b along the least left singular vector. "
                      "Datum applied before recovery. No modification of the native VTK."))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    for name in ("linux", "windows", "out"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--candidate", type=Path, help="Original Punto20 volume for the baseline comparison")
    run(**vars(parser.parse_args()))
