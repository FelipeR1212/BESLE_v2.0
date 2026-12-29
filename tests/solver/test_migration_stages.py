"""Deterministic migration controls, independent of the archived VTKs and BLAS dispatch."""
from fractions import Fraction
from unittest import TestCase
from unittest.mock import patch

import numpy as np

from migration_stages import (TERMS, exact_projection, half_inputs, identical, multiply,
                              profile, signed_terms, threshold)


class StrictProducts(TestCase):
    def test_preserve_product_order(self):
        a = np.zeros((2, 15, 15))
        a[0, 0, :3] = 2.**60, 1., -2.**60
        a[1, 0, :3] = 2.**60, -2.**60, 1.
        b = np.ones((2, 15, 3))
        out = multiply(a, b)
        np.testing.assert_array_equal(out[:, 0], [[0.]*3, [1.]*3])
        self.assertEqual(np.count_nonzero(out), 3)

    def test_different_shapes_rejected(self):
        with self.assertRaises(ValueError):
            multiply(np.ones((1, 15, 15)), np.ones((2, 15, 3)))

    def test_byte_check_includes_zero_sign_and_shape(self):
        a = np.array([0., 1.])
        self.assertTrue(identical(a, a.copy()))
        self.assertFalse(identical(a, np.array([-0., 1.])))
        self.assertFalse(identical(a, a.reshape(2, 1)))

    def test_normalized_loads(self):
        half = np.ones((1, 15, 3))
        source = {'legacy': {'b': 2*half}, 'half': {'b': half},
                  'auto-blas': {'b': np.nextafter(half, np.inf)}}
        self.assertIs(half_inputs(source)['half'], half)
        source['legacy']['b'][0, 0, 0] = np.nextafter(2., np.inf)
        with self.assertRaises(ValueError):
            half_inputs(source)


class StrictStages(TestCase):
    def test_cancellation_and_fixed_denominator(self):
        small = Fraction(1, 2**95)
        parts = signed_terms([1., 1+small, 1., 3., 0., 2., 2., 2.])
        self.assertEqual(parts['observed'], 1/threshold(1.))
        self.assertEqual(parts['undo_export'], float(small/Fraction(threshold(1.))))
        self.assertEqual(parts['undo_export'], -parts['undo_product'])
        self.assertLess(parts['undo_lu'], 0.)
        self.assertEqual(parts['equations'], parts['undo_inversion'])
        self.assertEqual(set(parts), {'observed', *TERMS})

    def test_reject_missing_stage(self):
        with self.assertRaises(ValueError):
            signed_terms([0., 1.])

    def test_regional_average_rounds_only_at_end(self):
        x = np.full((6, 3), Fraction(1, 3), dtype=object)
        x[1] = Fraction(2**60), Fraction(1), Fraction(-2**60)
        with patch('migration_stages.exact_solution', return_value=x):
            v = exact_projection(np.eye(3), [None], [None], [np.arange(3)])
        self.assertEqual(v[0, 0], Fraction(1, 3_000_000))
        self.assertEqual(v[0, 1], v[0, 0])
        np.testing.assert_array_equal(v[0], v[2])

    def test_reject_uncovered_vertex(self):
        x = np.full((6, 3), Fraction(0), dtype=object)
        with patch('migration_stages.exact_solution', return_value=x):
            with self.assertRaises(ValueError):
                exact_projection(np.eye(3), [None], [None], [np.arange(2)])


class StrictObserver(TestCase):
    def test_count_duplicates_and_endpoint_equality(self):
        d = np.ones((4, 6))
        d[:3, 2] = -1.25
        d[-1, 1] = np.nextafter(1., np.inf)
        result = profile(d, np.ones_like(d), np.array([158, 158, 158, 1]))
        self.assertEqual((result['excess'], result['sites']), (4, 2))
        self.assertEqual((result['peak_vertex'], result['peak_tensor']), (159, '33'))

    def test_invalid_radius(self):
        for value in (0., -1., np.nan, np.inf):
            with self.subTest(value=value), self.assertRaises(ValueError):
                profile(np.zeros((1, 6)), np.full((1, 6), value), np.array([0]))


class MatchedControls(TestCase):
    @staticmethod
    def inventory():
        from itertools import product
        from migration_stages import CASES, KERNELS, LEVELS, PLATFORMS, SOURCES, TRACED
        t = {'cross': [], 'controls': []}
        for s, c, r, v, k in product(PLATFORMS, CASES, SOURCES, LEVELS, KERNELS):
            label = dict(system=s, matrix=c, rhs=r, MPa=v)
            for j in KERNELS:
                t['cross'].append(dict(**label, factor=k, inversion=j, excess=int(j != k),
                                       peak=5. if j != k else 0.25))
            for m in TRACED:
                if m != 'inverse':
                    t['controls'].append(dict(**label, kernel=k, method=m,
                                              excess=int(m == 'direct'), peak=2. if m == 'direct' else 0.5))
        return t

    def test_exclude_mixed_inversions(self):
        from migration_stages import matched_design
        results = matched_design(self.inventory())
        self.assertEqual(results['inverse'], dict(trials=48, flagged=0, peak=0.25))
        self.assertEqual(results['direct']['flagged'], 48)

    def test_mislabelled_and_missing_observations(self):
        from migration_stages import matched_design
        t = self.inventory()
        first = t['controls'].pop(0)
        with self.assertRaises(ValueError):
            matched_design(t)
        t['controls'].append(t['controls'][0])
        with self.assertRaises(ValueError):
            matched_design(t)
        t['controls'][-1] = dict(first, MPa=51)
        with self.assertRaises(ValueError):
            matched_design(t)

    def test_absolute_part_of_radius_does_not_scale(self):
        from migration_stages import projected_scores
        x = np.zeros((1, 15, 3))
        x[0, 1, :] = .00075
        target = np.full((3, 6), Fraction(0), dtype=object)
        scores = dict(projected_scores([np.arange(3)], np.eye(3), x, target, np.zeros(3, int)))
        self.assertAlmostEqual(scores[50]['peak'], .75)
        self.assertEqual(scores[50]['excess'], 0)
        self.assertAlmostEqual(scores[100]['peak'], 1.5)
        self.assertEqual(scores[100]['excess'], 3)
