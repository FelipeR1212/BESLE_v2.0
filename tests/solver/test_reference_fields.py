"""Offline checks of the reference diagnostics. Requires NumPy."""
from pathlib import Path
from fractions import Fraction
from tempfile import TemporaryDirectory
import unittest
from zipfile import ZipFile

import numpy as np
from check_reference_fields import HERE, rigid_modes
from p0_precision import solve, geometry
from profile_matrix import check_series, input_files, method, paired_bar


class ReferenceChecks(unittest.TestCase):
    def test_exact_local_recovery(self):
        a = np.array([[0., 3.], [4., 1.]])
        b = np.array([[1., 3., 0.1], [0., 2., 0.]])
        result = solve(a, b)
        self.assertEqual(result[1], [Fraction(1, 3), 1, Fraction.from_float(0.1)/3])
        self.assertEqual(result[0], [Fraction(-1, 12), Fraction(1, 4), -Fraction.from_float(0.1)/12])
        with self.assertRaisesRegex(ValueError, 'singular'):
            solve(np.array([[1., 2.], [3., 6.]]), b)

    def test_region_averaging_never_crosses_interfaces(self):
        xyz, ids, groups = geometry()
        self.assertEqual(len(xyz), 1440)
        self.assertEqual(len(groups), 260)
        self.assertLess(len(np.unique(xyz, axis=0)), len(groups))
        for i, rows in enumerate(groups):
            self.assertTrue(np.all(ids[rows] == i))
            self.assertTrue(np.all(xyz[rows] == xyz[rows[0]]))
            self.assertEqual(len(set(rows//144)), 1)

    def test_reject_unpaired_inputs(self):
        with TemporaryDirectory() as temp, ZipFile(Path(temp)/"bad.zip", "w") as z:
            for mode in ("controlled", "standard"):
                z.writestr(mode+"/transient_17280/BESLE.nml", mode)
            with self.assertRaisesRegex(ValueError, 'changed input'):
                paired_bar(z, 2, False, "unused")

    def test_shear_constraint_ranks(self):
        for key, rank, z in (("static_shear", 5, True), ("static_shear_supported", 6, False)):
            text = (HERE / "reference" / (key + ".nml")).read_text()
            result = rigid_modes(text)
            self.assertEqual((result["rank"], result["nullity"], result["free_z"]), (rank, 6-rank, z))
            with self.assertRaises(ValueError):
                rigid_modes(text.replace("box_face_3", "box_face_4"))

    def test_missing_or_repeated_regions_and_mixed_methods(self):
        log = ("Core: Sandybridge\nStress recovery: balanced DGESV\n" +
               "".join(f"DRM mass ordered solve, n=432 region={i}\n" for i in range(1,11)) +
               "TOTAL PROCESSING TIME\n")
        with TemporaryDirectory() as temp, ZipFile(Path(temp) / "controls.zip", "w") as z:
            methods = []
            for name, enc in (("Linux","utf8"), ("Windows","utf-16")):
                prefix = name + "/"
                z.writestr(prefix + "BESLE.log", log.encode(enc))
                method(z, prefix, "P0", name, methods)
                self.assertEqual(methods[-1]["mass"], "ordered")
            for n, invalid in enumerate((log.replace("region=10", "region=2"),
                                         log.replace("ordered", "transpose", 1),
                                         log.replace("n=432", "n=1728", 1),
                                         log.replace("TOTAL PROCESSING TIME", "BESLE ABORTED"))):
                prefix = f"bad-{n}/"
                z.writestr(prefix + "BESLE.log", invalid)
                with self.assertRaises(ValueError):
                    method(z, prefix, "P0", "bad", methods)
            z.writestr("transpose/BESLE.log", log.replace("ordered", "transpose"))
            with self.assertRaises(ValueError):
                method(z, "transpose/", "P0", "old", methods, ordered=True)
            self.assertEqual(len(methods), 2)
            method(z, "transpose/", "P0", "old", methods)
            self.assertEqual(methods[-1]["mass"], "transpose")

    def test_changed_input_or_incomplete_series(self):
        with TemporaryDirectory() as temp, ZipFile(Path(temp) / "short.zip", "w") as z:
            hashes = {}
            for label, raw in (("L", b"1\n"), ("W", b"1\r\n"), ("bad", b"2\n")):
                z.writestr(label + "/mesh.dat", raw)
            for prefix in ("L/", "W/"):
                input_files(z, prefix, "case", ["mesh.dat"], hashes)
            with self.assertRaises(ValueError):
                input_files(z, "bad/", "case", ["mesh.dat"], hashes)
            z.writestr("Results/Results_1.vtk", b"incomplete")
            with self.assertRaisesRegex(ValueError, "VTK inventory"):
                check_series("P0", {"test": (z,"Results/",None)}, 1440, 200, Path(temp))


if __name__ == "__main__":
    unittest.main()
