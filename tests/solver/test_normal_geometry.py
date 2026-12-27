"""Geometry and stress checks without MPI or archived observations."""
from collections import Counter
from pathlib import Path
from shutil import copyfile
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from group_cases import cube
from mean_z_audit import NORMALS, ROOT, recovery
from mean_z_trial import mirror_z, refined, reverse_winding
from normal_replay import replace_normals


class GeometryTests(unittest.TestCase):
    def test_mesh_controls(self):
        for mode in (mirror_z, refined, reverse_winding):
            with self.subTest(mode=mode.__name__), TemporaryDirectory() as tmp:
                p = Path(tmp)/"cube.dat"
                copyfile(ROOT/"cube.dat", p)
                original = cube(p)
                mode(p)
                points, cells, normals = cube(p)
                edges = Counter(tuple(sorted(pair)) for a, b, c in cells
                                for pair in ((a, b), (b, c), (c, a)))
                self.assertEqual(set(edges.values()), {2})
                self.assertEqual(len(points)-len(edges)+len(cells), 2)
                tri = np.array(points)[np.array(cells)-1]
                cross = np.cross(tri[:, 1]-tri[:, 0], tri[:, 2]-tri[:, 0])
                np.testing.assert_allclose(abs((cross*normals).sum(axis=1)).sum(), 12)
                if mode == refined:
                    self.assertEqual((len(points), len(cells)), (386, 768))
                if mode == reverse_winding:
                    mode(p)
                    self.assertEqual(cube(p), original)
                if mode == mirror_z:
                    groups = {tuple(map(tuple, t)) for t in tri}
                    for t in tri:
                        self.assertIn(tuple((x, y, 1-z) for x, y, z in t), groups)

    def test_recorded_system_reversal(self):
        # A tilted triangle with negative winding relative to +Z.
        a = np.zeros((1, 15, 15))
        a[0, 9, [6, 13, 11]] = [0., 1., .2]
        a[0, 12, [6, 13, 11]] = [1., 0., .1]
        old = np.array([.1, .2, 1.])/np.sqrt(1.05)
        for i, cols in enumerate(([0, 5, 4], [5, 1, 3], [4, 3, 2]), 6):
            a[0, i, cols] = old
        ref = np.array([[0., 0., 1.]])
        bad = a.copy()
        bad[0, 7, 5] = 0.
        with self.assertRaisesRegex(ValueError, "traction rows"):
            replace_normals(bad, ref)
        stats = replace_normals(a, ref)
        self.assertGreater(stats["old_nonorthogonality"], .2)
        self.assertLess(stats["new_nonorthogonality"], 1.e-15)
        np.testing.assert_allclose(a[0, 6, [0, 5, 4]], old*[-1, -1, 1])

    def test_renamed_p2_folder(self):
        from contextlib import redirect_stdout
        from io import StringIO
        from regression import metrics
        points, cells, _ = cube(ROOT/"config"/"Model.dat")
        xyz = np.array(points)[np.array(cells).ravel()-1]*.001
        u = np.zeros_like(xyz)
        u[:, 0] = xyz[:, 0]*.000485
        with TemporaryDirectory() as tmp, redirect_stdout(StringIO()):
            folder = Path(tmp)/"reversed"
            dest = folder/"Results"
            dest.mkdir(parents=True)
            (folder/"BESLE.log").write_text("STEP : 1\nTOTAL PROCESSING TIME\n")
            (dest/"run_parameters.txt").write_text("Active MPI processes: 4\n")
            with (dest/"Results.vtk").open("w") as f:
                print("POINTS 576 double", file=f)
                np.savetxt(f, xyz+u)
                print("CELLS 192 768", file=f)
                for j in range(0, 576, 3):
                    print(3, j, j+1, j+2, file=f)
                print("Disp 3 576 double", file=f)
                np.savetxt(f, u)
                print("sigma_VM 1 576 double", file=f)
                np.savetxt(f, np.zeros((576, 1)))
                for field in ("Sigma_ij", "Epsilon_ij"):
                    print(field, "6 576 double", file=f)
                    np.savetxt(f, np.zeros((576, 6)))
            check = metrics("P2A", folder, 4, False)
            self.assertEqual(check["initial_face"]["samples"], 144)
            self.assertAlmostEqual(check["initial_face"]["area_mean_m"]*1.e6, 4.85)
            self.assertEqual(check["area_reference"]["status"], "passed")
            self.assertFalse(check["guide_mean_pass"])

    def test_affine_patch(self):
        # Define u(x) on the current geometry by its constant gradient,
        # then compute reference tractions from the exact stress tensor.
        from shear_audit import L
        points, cells, normals = cube(ROOT/"config"/"Model.dat")
        ids = np.array(cells).ravel()-1
        xyz = np.array(points)[ids]
        face = {tuple(n): k+1 for k, n in enumerate(NORMALS)}
        bc = np.ones((192, 19))
        bc[:, 0] = [face[n] for n in normals]
        bc[:, 2::2] = 0
        g = np.array([[.001, .002, 0], [.003, -.002, .001], [0, .002, .0001]])
        strain = (g+g.T)/2
        stress = 2*strain+1.5*np.trace(strain)*np.eye(3)
        pos = L @ xyz.reshape(-1, 3, 3) @ np.linalg.inv(np.eye(3)-g).T
        d = (pos @ g.T).reshape(-1, 3)
        m = np.cross(pos[:, 0]-pos[:, 2], pos[:, 1]-pos[:, 2])
        m *= np.sign((m*normals).sum(axis=1))[:, None]/np.linalg.norm(m, axis=1)[:, None]
        traction = np.repeat(m@stress.T, 3, axis=0)
        new, info = recovery(ids, xyz, bc, d, traction, 2.6, False)
        old, _ = recovery(ids, xyz, bc, d, traction, 2.6, True)
        i, j = [0, 1, 2, 1, 0, 0], [0, 1, 2, 2, 2, 1]
        self.assertEqual(info["reversed"], 96)
        self.assertLess(abs(new["Sigma_ij"]*1.e6-stress[i, j]).max(), 1.e-14)
        self.assertLess(abs(new["Epsilon_ij"]-strain[i, j]).max(), 1.e-14)
        self.assertGreater(abs(old["Sigma_ij"]*1.e6-stress[i, j]).max(), 1.e-6)


if __name__ == "__main__":
    unittest.main()
