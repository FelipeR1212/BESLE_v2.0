"""Boundary cases for fixed-reference intervals."""
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np

from audit_e945c4c.lectura import huella
from p2_sampling import FIELDS
from reference_intervals import location_gaps, p2, validate_sequence
from test_p2_sampling import vtk


class Intervals(unittest.TestCase):
    def test_component_failure_can_still_overlap(self):
        a = {key: np.zeros((2, width)) for key, width in FIELDS.items()}
        b = {key: r.copy() for key, r in a.items()}
        b["Disp"][0, :] = [1.e-9, -1.5e-9, 3.e-9]
        b["Sigma_ij"][1, 5] = -3.e-9
        rows = list(location_gaps(a, b))
        self.assertEqual([(r["row"], r["component"], r["disjoint"]) for r in rows],
                         [(1, 2, False), (1, 3, True), (2, 6, True)])
        self.assertEqual([r["gap"] for r in rows], [r["gap"] for r in location_gaps(b, a)])

    def test_touching_closed_intervals(self):
        a = {key: np.zeros((1, width)) for key, width in FIELDS.items()}
        b = {key: r.copy() for key, r in a.items()}
        b["Disp"][0, 0] = 2.
        with patch("reference_intervals.TOLERANCE", dict(atol=1., rtol=0.)):
            row, = location_gaps(a, b)
            self.assertEqual(row["gap"], 0.)
            self.assertFalse(row["disjoint"])

    def test_p2_peak_cannot_move_whole_mean(self):
        a = p2(vtk(peak=True))
        self.assertEqual(a["rows"], 144)
        self.assertTrue(a["disjoint"])
        self.assertFalse(a["passed"])
        self.assertAlmostEqual(a["allowed_mean_um"][1], (4.85+.076*4/144)*1.000001+.001)
        self.assertAlmostEqual(a["guide_um"][0], 4.90137)

    def test_p2_agreement(self):
        result = p2(vtk(end_displacement=4.926e-6))
        self.assertTrue(result["passed"])
        self.assertFalse(result["disjoint"])

    def test_guide_failure_with_overlapping_intervals(self):
        result = p2(vtk(end_displacement=4.901e-6))
        self.assertFalse(result["passed"])
        self.assertFalse(result["disjoint"])

    def test_reject_wrong_inputs_and_partial_sequence(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)/"Results"
            root.mkdir()
            (root.parent/"BESLE.nml").write_bytes(b"invalid")
            with self.assertRaisesRegex(ValueError, "configuration"):
                validate_sequence(root)
            with patch("reference_intervals.P0_INPUT", huella(b"invalid")):
                with self.assertRaisesRegex(ValueError, "200"):
                    validate_sequence(root)
