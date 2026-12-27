"""Independent affine and biased-corner controls for the P2 checker."""
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

from group_cases import cube
from p2_controls import GRID, MESH, ORDERS, cases, pair, prepare
from p2_sampling import FIXTURE, sample


def vtk(path=FIXTURE, *, end_displacement=4.85e-6, peak=False, corrupt=False, scale=1., change=False):
    points, triangles, _ = cube(path)
    ids = [j-1 for tri in triangles for j in tri]
    rows = [tuple(x*.001 for x in points[i]) for i in ids]
    dx = [end_displacement*(p[0]/.01) + (7.6e-8 if peak and p == (.01, 0., .01) else 0.) for p in rows]
    text = ["# vtk DataFile Version 2.3", "Results.vtk", "ASCII", "DATASET UNSTRUCTURED_GRID",
            "POINTS 576 double"]
    text += [f"{p[0]+scale*d} {p[1]} {p[2]}" for p, d in zip(rows, dx)]
    text.append("CELLS 192 768")
    text += [f"3 {j} {j+1} {j+2}" for j in range(0, 576, 3)]
    text += ["CELL_TYPES 192", " ".join(["5"]*192), "POINT_DATA 576", "FIELD Results 4", "Disp 3 576 double"]
    text += [f"{d} 0 0" for d in dx]
    text.append("Sigma_ij 6 576 double")
    text += [f"{j + 1 if change and k == 2 else j} 0 0 0 0 0" for k, j in enumerate(ids)]
    text += ["sigma_VM 1 576 double"] + ["1"] * 576
    text += ["Epsilon_ij 6 576 double"] + ["0 0 0 0 0 0"] * 576
    if corrupt:
        text[text.index("CELLS 192 768")+1] = "3 0 1 1"
    return "\n".join(text).encode("ascii")


class P2Tests(unittest.TestCase):
    def test_uniform(self):
        result = sample(vtk())
        self.assertEqual((result["face_rows"], result["vertices"], result["area_triangles"]), (144,25,32))
        for k in ("sample_um", "vertex_um", "area_um", "maximum_um"):
            self.assertAlmostEqual(result[k], 4.85)
        self.assertIsNone(result["positive_gap_m"])
        self.assertTrue(all(m["full_face"] for m in result["deformed_windows_m"].values()))

    def test_corner_does_not_pass_for_mean(self):
        result = sample(vtk(peak=True))
        self.assertEqual(result["historical_mean"]["status"], "failed")
        self.assertEqual(result["subset_sizes_rounding_to_target"], [4])
        self.assertEqual(result["deformed_windows_m"]["1e-8"]["vertices"], 1)
        self.assertEqual(result["deformed_windows_m"]["1e-6"]["rows"], 144)
        self.assertAlmostEqual(result["sample_um"], 4.85+.076*4/144)
        self.assertAlmostEqual(result["maximum_um"], 4.926)

    def test_input_must_be_physical_mesh(self):
        for bad in (vtk(corrupt=True), vtk(scale=2.), vtk().replace(b"Disp 3", b"Disp 2"),
                    vtk().replace(b"0 0 0 0 0 0", b"nan 0 0 0 0 0", 1)):
            with self.assertRaises(ValueError):
                sample(bad)

    def test_orders_and_fields(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)/"controls"
            prepare(root)
            for mode in ORDERS:
                other = root/("P2A-"+mode)/MESH
                self.assertTrue(pair(vtk(), vtk(other))["passed"])
                r = pair(vtk(), vtk(other, change=True))
                self.assertFalse(r["passed"])
                self.assertEqual(r["violations"]["Sigma_ij"], 1)

    def test_time_controls_change_only_two_parameters(self):
        cases_by_name = {name: cfg for name,cfg,mode in cases() if not mode}
        self.assertEqual(len(cases_by_name), 9)
        original = (FIXTURE.parent/"P2B.nml").read_text()
        for rho,dt in GRID:
            cfg = cases_by_name[f"t-{rho}-{dt}"]
            line = f"transient = 1, time_steps = 1, dt = 1.d-{dt}, density = 1.d-{rho}"
            self.assertEqual(cfg.replace(line, "transient = 0"), original)


if __name__ == "__main__":
    unittest.main()
