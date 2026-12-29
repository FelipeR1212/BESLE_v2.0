"""Small format and binding tests. No Actions downloads or browser required."""
from base64 import b64decode
import copy
import gzip
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from acceptance import TOLERANCE, guide
from desktop_evidence import PIN, digest
from desktop_pair import SERIES, SINGLES, bind, check_pair
from desktop_review import ARTIFACTS, AREA_REFERENCE_M, P2_LIMIT, pack, render
from test_p2_sampling import vtk


def example():
    host = dict(scope="fixture", desktop=False, p2_guide_pass=False, p2_um=[4.854815]*2)
    faces = {k:dict(samples=144, vertices=25, triangles=32, clamped=144, sample_um=4.854815,
                    area_um=4.847861, maximum_um=4.925610, guide="failed", area="passed")
             for k in ("P2A", "P2B")}
    pairs = {}
    for k in SERIES+SINGLES:
        steps = 200 if k in SERIES else 1
        tokens = 29775 if k in SERIES+("Quick",) else 11919
        pairs[k] = dict(files=steps, tokens=steps*tokens, violations=0, failed_steps=[], examples=[],
                        status="passed", relative_l2_error=0.)
    criterion = guide(0.)
    report = dict(schema=1, version=PIN["commit"], binding={"estado":"a"}, desktop=False, scope="server",
                  verified_files=604, references={k:ARTIFACTS[k] for k in ("server1","candidate","archive")},
                  tolerances=TOLERANCE.copy(), pairs=pairs, faces=faces, load=dict(limit=1.e-8, mitad=0, normal=0),
                  targets=dict(sample=dict(target=criterion["target_m"],limit=criterion["limit"]),
                               area=dict(target=AREA_REFERENCE_M,limit=P2_LIMIT)))
    return report, host


class NumericReview(unittest.TestCase):
    def test_lossless_tokens(self):
        raw = vtk(peak=True)
        p = pack(raw,576,"Results.vtk")
        b = gzip.decompress(b64decode(p["data"]))
        self.assertEqual((digest(b),digest(raw)),(p["sha"],p["raw"]))
        values = np.frombuffer(b, "<f8")
        self.assertEqual(len(values),11919)
        self.assertEqual(values[:2].tolist(),[2.3,576.])
        self.assertEqual(values[-1],0.)

    def test_invalid_mesh(self):
        with self.assertRaises(ValueError):
            pack(vtk(corrupt=True),576,"Results.vtk")

    def test_local_template(self):
        with TemporaryDirectory() as folder:
            dest = Path(folder)/"test.html"
            render({"value":"</script>"},dest)
            text = dest.read_text(encoding="utf8")
            self.assertIn("connect-src 'none'",text)
            self.assertIn(r"\u003c/script>",text)
            self.assertNotIn("__BESLE_",text)
            self.assertIn("desktopEngine(refs)",text)
            with self.assertRaises(FileExistsError):
                render({},dest)

    def test_bound_summary_does_not_certify_desktop(self):
        report, host = example()
        answer = bind(report,host,report["binding"])
        self.assertFalse(answer["desktop"] or answer["full_gate_evaluated"])
        self.assertEqual(answer["historical_p2"],"failed")
        self.assertEqual(answer["local_reference"],"passed")

    def test_wrong_record_or_scope_rejected(self):
        report, host = example()
        for data in (dict(binding={}),dict(desktop=True),dict(scope="windows11-x64"),
                     dict(tolerances={}),dict(verified_files=603)):
            with self.subTest(data=data), self.assertRaises(ValueError):
                bind({**report,**data},host,report["binding"])

    def test_p2_has_independent_historical_flag(self):
        report, host = example()
        for mutation in (dict(guide="passed"),dict(samples=4),dict(sample_um=4.926),
                         dict(area_um=float("nan")),dict(area="failed")):
            with self.subTest(mutation=mutation), self.assertRaises(ValueError):
                updated = copy.deepcopy(report)
                updated["faces"]["P2A"].update(mutation)
                bind(updated,host,report["binding"])

    def test_load_limit_and_bad_norm(self):
        r, h = example()
        r["load"]["normal"] = 2.e-8
        self.assertEqual(bind(r,h,r["binding"])["local_reference"],"failed")
        r["pairs"]["profiles"]["relative_l2_error"] = float("nan")
        with self.assertRaises(ValueError):
            bind(r,h,r["binding"])

    def test_examples_must_exceed_limits(self):
        r, _ = example()
        pair = r["pairs"]["archive"]
        case = dict(step=1, field="Sigma_ij", row=867, component=2, reference=0.,
                    measured=2.e-9, limit=1.e-9)
        pair.update(status="failed", violations=1, examples=[case],
                    failed_steps=[dict(step=1, violations=1, relative_l2_error=1.e-12)])
        check_pair("archive",pair)
        for change in (dict(violations=0),dict(status="passed"),dict(tokens=29775),dict(examples=[]),
                       dict(examples=[dict(case,measured=1.e-9)]),dict(examples=[dict(case,row=1441)])):
            with self.subTest(change=change), self.assertRaises(ValueError):
                check_pair("archive",{**pair,**change})


if __name__ == "__main__":
    unittest.main()
