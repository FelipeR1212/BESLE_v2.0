"""Small offline controls, including a deliberately missing sparse entry."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from acceptance import compare, full_general, guide, installed_checks
from compare_assembly import compare as compare_pattern
from p2_face import area_check, AREA_REFERENCE_M


class Controls(unittest.TestCase):
    def test_missing_and_failed_criteria(self):
        self.assertEqual(guide(4.926e-6)["status"],"passed")
        self.assertEqual(guide(4.854815e-6)["status"],"failed")
        self.assertEqual(guide(None)["status"],"missing")
        with TemporaryDirectory() as folder:
            p=Path(folder)
            self.assertEqual(full_general(p)["status"],"missing")
            self.assertEqual(compare(p,p,1)["status"],"missing")
            (p/"BESLE.log").write_text("MUMPS ERROR")
            self.assertEqual(full_general(p)["status"],"failed")
            (p/"summary.json").write_text(json.dumps({"errors":{"n8/multireg_tension":"Timeout"}}))
            checks={}
            installed_checks(p,checks)
            self.assertEqual(len([k for k in checks if k.startswith("installed/")]),44)
            self.assertEqual(checks["installed/n8/multireg_tension"]["status"],"failed")
            self.assertEqual(checks["P2-mean/n2/P2A"]["status"],"missing")

    def test_internal_area_and_historical_mean_are_distinct(self):
        face = dict(samples=144, triangles=32, unique_vertices=25, fixed_max_abs_m=0.0,
                    face_area_m2=1.e-4, area_mean_m=4.847861e-6, max_m=4.925610e-6)
        self.assertEqual(area_check(face)["status"], "passed")
        self.assertEqual(guide(4.854815e-6)["status"], "failed")
        self.assertEqual(area_check(None)["status"], "missing")
        for bad in (dict(triangles=31), dict(samples=143), dict(unique_vertices=24),
                    dict(fixed_max_abs_m=1.e-12), dict(face_area_m2=1.e-5),
                    dict(area_mean_m=face["max_m"]), dict(area_mean_m=float("nan")),
                    dict(area_mean_m=AREA_REFERENCE_M*0.99499),
                    dict(area_mean_m=AREA_REFERENCE_M*1.00501)):
            self.assertEqual(area_check({**face, **bad})["status"], "failed", bad)

    def test_sparse_pattern(self):
        with TemporaryDirectory() as folder:
            a,b=Path(folder)/"a",Path(folder)/"b"
            # row 66, column 3, dimension 100, packed index 6503.
            a.write_text("A_BLOCK 1 1 0 0 0\nA_BLOCK 1 2 1 6503 6503\n"
                         "A_BLOCK 2 1 0 0 0\nA_BLOCK 2 2 1 6503 6503\n"
                         "A_SMALL 66 3 1.1E-25\nA_END 100 1 1\n")
            b.write_text("A_BLOCK 1 1 0 0 0\nA_BLOCK 1 2 0 0 0\n"
                         "A_BLOCK 2 1 0 0 0\nA_BLOCK 2 2 0 0 0\nA_END 100 0 0\n")
            self.assertTrue(compare_pattern(a,a)["matching_summaries"])
            matches=compare_pattern(a,b)["candidates_confirmed_by_both_partitions"]
            self.assertEqual(matches,[dict(row=66,column=3,extra_in="left",left_small=1.1e-25,right_small=None)])
            b.write_text("A_BLOCK 1 1 0 0 0\n")
            with self.assertRaises(ValueError):
                compare_pattern(a,b)


if __name__=="__main__":
    unittest.main()
