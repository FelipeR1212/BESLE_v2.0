"""Fast regression tests for the a2e9bb2 diagnostics. No solver binary needed."""
import unittest

import numpy as np

from candidate_exceptions import P0, TOLERANCE, gate_check, margins, printed_checks
from installed_p0 import BUILD, ENGINE, LAUNCHER, RANKS, SETUP
from shear_audit import spectrum, vectors
from shear_probe import FREE, N, gauges, matrix


def coo(rows, cols, values):
    size = len(values)
    return (np.array([3, size, 1, size], "<i8").tobytes() +
            np.array(rows+cols, "<i4").tobytes() + np.asarray(values, "<f8").tobytes())


class ShearTests(unittest.TestCase):
    def test_coo_layout(self):
        ids = [1, 2, 3]
        np.testing.assert_array_equal(matrix(coo(ids, ids, [1.]*3), 3, 1), np.eye(3))
        for invalid in (coo(ids, [0, 2, 3], [1.]*3), coo([1, 1, 3], [1, 1, 3], [1.]*3),
                        coo(ids, ids, [1., np.inf, 3.]), coo(ids, ids, [1.]*3)[:-8]):
            with self.assertRaises(ValueError):
                matrix(invalid, 3, 1)

    def test_duplicate_entry_with_all_columns_present(self):
        with self.assertRaises(ValueError):
            matrix(coo([1, 1, 2, 3], [1, 1, 2, 3], [1.]*4), 3, 1)

    def test_vector_map(self):
        data = np.zeros(8*N+192*19, "<f8")
        pos = N+192*19
        data[N+192] = 1.   # prescribed traction, first DOF
        data[pos] = .5
        data[pos+N] = .5
        self.assertEqual(vectors(data.tobytes())[3][0, 0], .5)
        data[pos+N] = 0.
        with self.assertRaisesRegex(ValueError, "mismatch"):
            vectors(data.tobytes())
        with self.assertRaisesRegex(ValueError, "layout"):
            vectors(data[:-1].tobytes())

    def test_free_mode_and_incompatible_load(self):
        # One null vector with two Z entries. The two prescriptions can
        # only differ by a rigid shift. Neither removes the load defect.
        a = np.eye(6)
        a[2, 5] = a[5, 2] = -1.
        a[:, 0] *= 1.e-9
        b = np.array([1., 0., 2., 0., 0., -1.])
        stats, left = spectrum(a, b, True)
        self.assertEqual(stats["numerical_rank"], 5)
        self.assertAlmostEqual(stats["z_alignment"], 1.)
        self.assertGreater(stats["left_defect"], 0.)
        mean, first = list(gauges(a, b))
        for _, x, detail in (mean, first):
            self.assertLess(abs(detail["datum_m"]), 1e-12)
            self.assertLess(detail["projected_residual"], 1e-12)
            self.assertAlmostEqual(detail["relative_defect"], stats["left_defect"])
            np.testing.assert_allclose(a@x, b-left*(left@b), atol=1e-12)
        np.testing.assert_allclose(mean[1]-first[1], [0., 0., .75, 0., 0., .75], atol=1e-12)
        a[5, 5] = 2.
        self.assertEqual(spectrum(a, b, False)[0]["numerical_rank"], 6)

    def test_unrelated_null_direction(self):
        a = np.eye(6)
        a[0, 3] = a[3, 0] = -1.
        with self.assertRaisesRegex(ValueError, "rigid"):
            list(gauges(a, np.ones(6)))


class ReconciliationTests(unittest.TestCase):
    def test_segment_covers_crossings(self):
        x = np.array([0., 2e-9, 2.])
        low = np.array([-2.e-9, 0., 1.])
        high = np.array([2.e-9, 0., 2.])
        best, worst = margins(x, low, high)
        self.assertLess(best[0], 0.)
        self.assertGreater(worst[0], 0.)
        self.assertEqual(best[1], worst[1])
        self.assertGreater(best[1], 0.)
        self.assertLess(best[2], 0.)
        for value in np.linspace(0., 1., 101):
            r = low + (high-low)*value
            diff = abs(r-x)-(1e-9+1e-6*abs(r))
            self.assertTrue(np.all((best <= diff) & (diff <= worst)))
        with self.assertRaises(ValueError):
            margins(x, high, low)

    def test_printed_observables_distinguish_locations(self):
        expected = ["s_xx no equador: 175.6", "s_xx na face: 99.9"]
        stdout = "s_xx na face: 99.8\ns_xx no equador: 175.6\n"
        self.assertEqual(printed_checks(expected, stdout), [expected[0], "s_xx na face: 99.8"])
        for bad in (stdout+stdout, expected[0]):
            with self.assertRaisesRegex(ValueError, "non-unique"):
                printed_checks(expected, bad)

    def test_exception_identity_not_only_count(self):
        keys = {f"P2-mean/n{n}/{mode}" for n in RANKS for mode in ("P2A", "P2B")}
        keys.update(f"shear-Z/n{n}/{FREE}" for n in RANKS)
        keys.update(("cross/n4/"+FREE, P0))
        checks = {name: dict(status="failed") for name in keys}
        checks.update({str(i): dict(status="passed") for i in range(98)})
        pin = dict(commit=BUILD, binary=ENGINE.upper(), launcher=LAUNCHER.upper(), installer=SETUP.upper())
        gate = dict(checks=checks, status="blocked", tolerances=TOLERANCE.copy(), binary_sha256=ENGINE)
        self.assertEqual(gate_check(gate, pin), keys)
        checks["0"], checks[P0] = checks[P0], checks["0"]
        with self.assertRaises(ValueError):
            gate_check(gate, pin)
        checks["0"], checks[P0] = checks[P0], checks["0"]
        gate["tolerances"]["rtol"] *= 2
        with self.assertRaises(ValueError):
            gate_check(gate, pin)


if __name__ == "__main__":
    unittest.main()
