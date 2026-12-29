"""Analytic limits and exact checks on outward-rounded P0 intervals."""
from fractions import Fraction as Q
from unittest import TestCase

import numpy as np

from guide_compatibility import incompatibility, interval, separation


class Compatibility(TestCase):
    def test_radii_and_both_signs(self):
        values = np.array([0., -1., 2.5, 1.e-16, -1.e-6, 80.77, -200.])
        low, high = interval(values)
        for x, a, b in zip(values, low, high):
            exact = Q(x)
            tolerance = Q(1, 10**9)+abs(exact)/10**6
            self.assertLessEqual(Q(a), exact-tolerance)
            self.assertGreaterEqual(Q(b), exact+tolerance)

    def test_constant_shear_and_half_factor(self):
        e = np.array([.0005, -.0005, 0.])
        good = np.array([100., -100., 0.])
        np.testing.assert_array_equal(incompatibility(good, e, 200000.), np.zeros(3))
        gap = incompatibility(good/2, e, 200000.)
        self.assertGreater(gap[0], 49.999)
        self.assertLess(gap[0], 50.)
        self.assertEqual(gap[0], gap[1])
        self.assertEqual(gap[2], 0.)

    def test_motion_in_both_fields_is_allowed(self):
        s = np.array([0., 0., 0., 0.])
        # Solve C*e = C*r(e)+(2+rtol)*r(0), including both relative terms.
        boundary = (Q(200002, 1)+Q(1, 10**6))/(200000*10**9*(1-Q(1, 10**6)))
        inside, outside = float(boundary-Q(1, 10**17)), float(boundary+Q(1, 10**17))
        e = np.array([1.e-9, inside, outside, -outside])
        actual = incompatibility(s, e, 200000.)
        self.assertEqual(list(actual > 0), [False, False, True, True])

    def test_strictly_disjoint_only(self):
        x, y, z = [np.array([v], dtype=float) for v in (0, 1, 2)]
        self.assertEqual(separation((x, y), (y, z))[0], 0.)
        self.assertEqual(separation((y, z), (x, y))[0], 0.)
        self.assertGreater(separation((x, x), (y, z))[0], .99)

    def test_wrong_input(self):
        for arg in (np.array([1]), np.array([np.nan]), np.array([np.inf])):
            with self.assertRaises(ValueError):
                interval(arg)
        with self.assertRaises(ValueError):
            incompatibility(np.zeros(3), np.zeros(4), 200000.)
        with self.assertRaises(ValueError):
            incompatibility(np.zeros(3), np.zeros(3), -2.)
