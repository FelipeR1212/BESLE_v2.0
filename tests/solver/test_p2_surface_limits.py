"""Analytic checks for areas of subsets of the initial P2 face."""
from fractions import Fraction as Q
from itertools import permutations
from unittest import TestCase

from p2_surface_limits import cap, certificate, clip


class LinearSurface(TestCase):
    def test_both_clipping_branches(self):
        for tri in permutations(map(Q, (0, 1, 2))):
            self.assertEqual(clip(tri, Q(1, 2)), (Q(7, 8), Q(25, 48)))
            self.assertEqual(clip(tri, Q(3, 2)), (Q(1, 8), Q(1, 48)))
            self.assertEqual(clip(tri, Q(1)), (Q(1, 2), Q(1, 6)))

    def test_ties_and_extremes(self):
        for tri in ((0, 0, 1), (0, 1, 1), (1, 1, 1)):
            tri = tuple(map(Q, tri))
            self.assertEqual(clip(tri, Q(-1)), (1, sum(tri)/3+1))
            self.assertEqual(clip(tri, Q(2)), (0, 0))
            self.assertEqual(clip(tri, min(tri)), (1, sum(tri)/3-min(tri)))

    def test_triangular_peak(self):
        a, b, witness = cap([(0, 0, 1)], Q(2, 3))
        self.assertLessEqual(a, Q(1, 4))
        self.assertGreaterEqual(b, Q(1, 4))
        self.assertLess(b-a, Q(1, 10**12))
        self.assertLess(witness, Q(2, 3))

    def test_disconnected_peaks(self):
        result = certificate([(0, 0, 1), (0, 0, 0), (1, 0, 0)], Q(2, 3))
        self.assertEqual(result['lower_parts_per_trillion'], 166666666666)
        self.assertEqual(result['upper_parts_per_trillion'], 166666666667)

    def test_constant_cell_at_cut(self):
        cells = [(0, 0, 0), (1, 1, 1)]
        lo, hi, _ = cap(cells, Q(3, 4))
        self.assertLessEqual(lo, Q(2, 3))
        self.assertGreaterEqual(hi, Q(2, 3))
        self.assertLess(hi-Q(2, 3), Q(1, 10**12))
        self.assertEqual(cap(cells, Q(1))[:2], (Q(1, 2), Q(1, 2)))

    def test_full_face_and_impossible(self):
        self.assertEqual(cap([(0, 1, 2)], 1)[:2], (1, 1))
        self.assertEqual(cap([(0, 1, 2)], 2)[:2], (0, 0))
        self.assertEqual(cap([(1, 1, 1)], 2)[:2], (0, 0))

    def test_incomplete_face(self):
        for cells in ([], [(0, 1)]):
            with self.assertRaises(ValueError):
                cap(cells, Q(1))
