"""Offline regressions for the P0 trace readers and independent geometric solution."""
from fractions import Fraction
from pathlib import Path
import unittest

import numpy as np

import p0_inverse_check as one
import p0_inverse_probe as short
import p0_series_check as series
import p0_series_probe as history
from p0_precision import solve


def element(s, t, n):
    # Voigt order 11,22,33,23,13,12. Build a system independently from
    # the three vector equations rather than taking a production trace.
    a = np.zeros((15, 15))
    b = np.zeros((15, 3))
    index = np.array([[0, 7, 5], [8, 1, 3], [6, 4, 2]])+6
    for j, (r, c) in enumerate(((0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1))):
        a[j, j] = 1.
        a[j, index[r, c]] -= 1.e11
        a[j, index[c, r]] -= 1.e11
        a[6+r, j] = n[c]
        a[6+c, j] = n[r]
    for i in range(3):
        a[9+i, index[i]] = s
        a[12+i, index[i]] = t
    b[6:9] = np.array([[5., -3., 7.], [1., 2., 9.], [0., 11., -1.]])
    b[9:] = np.arange(1, 7)[:, None]*2.**-30
    return a, b


class P0LocalTests(unittest.TestCase):
    def test_skew_tangents_and_tilted_normal(self):
        for n in ([0., 0., 1.], [0.25, -0.5, 1.], [-1., 1., -0.25]):
            with self.subTest(n=n):
                a, b = element([1., 2., 0.5], [-1., 1., 0.25], n)
                expected = np.array(solve(a, b)[:6], dtype=object)
                result = one.tangential_solution(a, b)
                self.assertTrue(np.array_equal(result, expected))
                self.assertFalse(np.array_equal(result[:, 0], result[:, 1]))

    def test_degenerate_plane_is_not_solved(self):
        for s, t, n in [([1, 0, 0], [2, 0, 0], [0, 0, 1]), ([1, 0, 0], [0, 1, 0], [0, 1, 0])]:
            with self.assertRaises(ValueError):
                one.tangential_solution(*element(s, t, n))

    def test_reject_incompatible_stiffness(self):
        a, b = element([1, 0, 0], [0, 1, 0], [0, 0, 1])
        a[0, 6]*=2
        with self.assertRaisesRegex(ValueError, "independent"):
            one.local(a, np.eye(15), b, np.zeros((15, 3)))

    def test_matrix_scaling_is_local(self):
        a, b = element([.005, 0, 0], [0, .005, 0], [0, 0, 1])
        initial = a.copy()
        raw, balanced = one.condition(a)
        self.assertGreater(raw, 1.e22)
        self.assertLess(balanced, 20)
        self.assertTrue(np.array_equal(a, initial))

    def test_unpack_fortran_order_and_sizes(self):
        raw = np.arange(short.TRACE_BYTES//8, dtype="<f8")
        w, a, v, b, x = one.unpack(raw.tobytes())
        self.assertEqual((w[1, 0], a[0, 1, 0], a[0, 0, 1], v[0, 0, 0]), (3, 10, 24, 234))
        self.assertEqual((b[0, 0, 0], x[0, 0, 0], a[1, 0, 0]), (459, 504, 549))
        with self.assertRaises(ValueError):
            one.unpack(raw[:-1].tobytes())
        raw[400] = np.nan
        with self.assertRaises(ValueError):
            one.unpack(raw.tobytes())

    def test_separate_inverse_and_application(self):
        a, b = element([1, 0, 0], [0, 1, 0], [0, 0, 1])
        inv = np.eye(15)
        inv[0, 6] = 3.
        x = inv@b
        x[0, 1] += 1.
        truth, applied, logged = one.local(a, inv, b, x)
        self.assertTrue(np.array_equal(truth, one.tangential_solution(a, b)))
        self.assertEqual(applied[0, 1], -9)
        self.assertEqual(logged[0, 1]-applied[0, 1], 1)
        self.assertEqual(np.count_nonzero(logged-applied), 1)

    def test_exact_signed_budget(self):
        v = [Fraction(i, 7) for i in [0, 0, 0, 0, 0, 3, 1, 1, 1, 1, 1]]
        budget = series.signed_budget(v)
        self.assertEqual(budget["inverse_MPa"], float(Fraction(3, 7)))
        self.assertEqual(budget["changed_system_MPa"], float(Fraction(-2, 7)))
        self.assertAlmostEqual(sum(budget.values()), 1./7)
        with self.assertRaises(ValueError):
            series.signed_budget(v[:-1])

    def test_same_count_at_different_rows(self):
        left = np.array([[0., 0.]])
        right = np.array([[2.e-9, 0.]])
        truth = one.as_q(right[:, ::-1])
        result = series.fixed_limits(left, right, truth, np.array([[True, False]]))
        self.assertEqual((result["archive_over"], result["missed"], result["extra"]), (1, 1, 1))
        self.assertEqual(result["installed_over"], 2)

    def test_boundary_counts_as_passing(self):
        left = np.zeros((1, 1))
        right = one.tolerance(left)
        result = series.fixed_limits(left, right, one.as_q(right), np.array([[False]]))
        self.assertEqual(result["archive_over"], 0)
        self.assertIsNone(result["archive_min_flagged_ratio"])
        self.assertEqual(result["archive_max_other_ratio"], 1.)

    def test_archived_terms_can_cancel(self):
        result = series.material_terms(1, 1, 0, Fraction(1, 5), 10)
        self.assertEqual(result, {"strain_MPa": 2., "residual_MPa": -2.})

    def test_selective_recording(self):
        src = (Path(__file__).resolve().parents[2]/short.F90).read_text()
        for name in history.WIDTH:
            modified = history.instrument(src, name)
            self.assertIn("CASE (1,13,78,79,172)", modified)
            self.assertEqual(modified.count("CLOSE(unit_trace)"), 1)
            self.assertLess(modified.index("aa_trace=Mat"), modified.index(
                "CALL DGETRF(" if name == "history" else "CALL recover_balanced("))
        with self.assertRaises(ValueError):
            history.instrument(src, "other")
        with self.assertRaises(ValueError):
            short.instrument(src+"\nEND SUBROUTINE gradient_u")
        self.assertIn("WRITE(capture_unit) capture_matrix, Mat", short.instrument(src))

    def test_missing_standard_step(self):
        with self.assertRaises(ValueError):
            series.direct(bytes(16), [])
        self.assertEqual(8*(9+480*history.WIDTH["history"]), short.TRACE_BYTES)


if __name__ == "__main__":
    unittest.main()
