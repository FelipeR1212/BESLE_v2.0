"""Synthetic coverage of the two P0 dispatch experiments."""
from fractions import Fraction
from unittest import TestCase

import numpy as np

from p0_kernel_pairs import contributions, distinct, overlap, stress_positions, threshold
from p0_kernel_stages import (KERNELS, LABELS, check_workers, contrasts, identical,
                              integers, metrics, project)


class LocationTests(TestCase):
    def test_direction_and_threshold(self):
        a = np.zeros((3, 2))
        b = threshold(a)
        self.assertFalse(stress_positions(a, b, 13))
        b[2, 0] = np.nextafter(b[2, 0], np.inf)
        self.assertEqual(stress_positions(a, b, 13), {(13, 3, 1)})
        self.assertFalse(stress_positions(b, a, 13))
        b[2, 0] = np.nan
        with self.assertRaises(ValueError):
            stress_positions(a, b, 13)

    def test_multiplicity_across_steps_and_components(self):
        raw = {(1, 1, 1), (1, 2, 1), (1, 2, 2), (13, 1, 1), (1, 3, 1)}
        self.assertEqual(distinct(raw, np.array([8, 8, 9])),
                         {(1, 9, 1), (1, 9, 2), (13, 9, 1), (1, 10, 1)})
        self.assertEqual(overlap(raw, {(1, 1, 1), (1, 3, 2)}),
                         dict(shared=1, additional=1, absent=4))

    def test_signed_paths_cover_both_endpoints(self):
        values = {'past-fast': 0., 'past-strict': 3., 'current-fast': 10., 'current-strict': 15.,
                  'legacy-ordered': -1., 'balanced-inverse': 18., 'standard': 17.}
        terms = contributions(-2., 19., values)
        limit = threshold(-2.)
        self.assertAlmostEqual(terms['total']*limit, 21.)
        self.assertAlmostEqual(terms['interaction_source']*limit, 2.)
        self.assertAlmostEqual(terms['interaction_recovery']*limit, 15.)
        self.assertAlmostEqual(terms['mass_legacy_recovery']*limit, -16.)
        self.assertAlmostEqual(terms['archive_to_history']*limit, 2.)
        self.assertAlmostEqual(terms['standard_to_candidate']*limit, 2.)

    def test_local_mask_is_positional(self):
        delta = np.array([[2., 1.], [2., 1.], [0., -4.]])
        mask = np.array([[True, False], [True, False], [True, False]])
        report = metrics(delta, np.ones_like(delta), mask, np.array([5, 5, 7]))
        self.assertEqual(report, dict(excess=3, sites=2, shared=2, additional=1, absent=1, max_ratio=4.))


class ProjectionTests(TestCase):
    def test_mixed_exponents(self):
        data = np.array([0., -0., np.nextafter(0., 1.), 0.3, -1.7, 1.e140])
        nums, power = integers(data)
        self.assertEqual([Fraction(v, 1 << power) for v in nums], [Fraction(x) for x in data])
        for bad in (np.inf, np.nan):
            with self.assertRaises(ValueError):
                integers(np.array([bad]))

    def test_against_fraction_full_product(self):
        rng = np.random.default_rng(53)
        w, x, b = (rng.normal(size=shape) for shape in ((3,3), (2,15,15), (2,15,3)))
        groups = [np.array([0, 3, 4]), np.array([1, 2]), np.array([5])]
        q = np.vectorize(Fraction, otypes=[object])
        raw = (q(w) @ (q(x[:, :6]) @ q(b)).transpose(0,2,1)).reshape(6,6)
        expected = np.zeros((6,6))
        for group in groups:
            expected[group] = raw[group].sum(axis=0) / (1_000_000 * len(group))
        np.testing.assert_array_equal(project(groups, w, x, b), expected)

    def test_preserve_small_term_during_cancellation(self):
        w = np.eye(3)
        x = np.zeros((1, 6, 3))
        x[0, 0] = [1.e24, 3., -1.e24]
        result = project([np.arange(3)], w, x)
        np.testing.assert_array_equal(result[:, 0], [1.e-6]*3)
        with self.assertRaisesRegex(ValueError, 'Missing'):
            project([np.arange(2)], w, x)
        with self.assertRaisesRegex(ValueError, 'Local matrix'):
            project([np.arange(3)], w, x, np.zeros((1,15,3)))


class StageTests(TestCase):
    def test_individual_effects_and_interaction(self):
        values = {(f,g): 5*i-2*j+3*i*j for i,f in enumerate(KERNELS) for j,g in enumerate(KERNELS)}
        first, second = KERNELS[:2]
        result = {(stage, fixed): value for stage, left, right, fixed, value in contrasts(values)
                  if (left, right) == (first, second)}
        self.assertEqual(len(result), 8)
        self.assertEqual(result['DGETRF', first], 5)
        self.assertEqual(result['DGETRI', first], -2)
        self.assertEqual(result['DGETRI', second], 1)
        self.assertEqual(result['interaction', ''], 3)
        self.assertEqual(result['both', ''], 6)

    def test_bitwise_inverses_and_pivots(self):
        mats = np.zeros((2, 15, 15))
        other = mats.copy()
        other[0, -1, -1] = -0.
        self.assertEqual(identical(mats, other), 1)
        piv = np.tile(np.arange(15), (3, 1))
        diff = piv.copy()
        diff[1, 7] += 1
        self.assertEqual(identical(piv, diff), 2)

    def test_require_same_binary_and_effective_kernel(self):
        workers = {}
        for phase in ('factor', 'inverse'):
            for k in KERNELS:
                lib = dict(threads=1, kernel=k, api='openblas', name='blas', version='v', sha256='d')
                workers[phase+k] = dict(phase=phase, requested=k, interpreter='p', scipy='s', numpy='n',
                    records=[dict(batch=t+str(step)) for t, step in LABELS], libs=[lib])
        check_workers(workers)
        leaf = workers['inverse'+KERNELS[0]]
        for name, value in [('threads', 2), ('kernel', KERNELS[1]), ('sha256', 'changed')]:
            lib = leaf['libs'][0]
            old, lib[name] = lib[name], value
            with self.assertRaises(ValueError):
                check_workers(workers)
            lib[name] = old
        leaf['records'].pop()
        with self.assertRaisesRegex(ValueError, 'Coverage'):
            check_workers(workers)
