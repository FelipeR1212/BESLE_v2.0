"""Synthetic checks for the P0 read-only analysis."""
from unittest import TestCase

import numpy as np

from p0_crosscheck import FACTORS
from p0_dispatch import BUILDS
from p0_dispatch_check import decompose, plan, vertex_rows
from p2_sampling import FIELDS


def empty():
    return {f: np.zeros((4, w)) for f, w in FIELDS.items()}


class ArchiveTests(TestCase):
    def test_identical_vertex_in_two_regions(self):
        a, b = empty(), empty()
        b["Sigma_ij"][:, 1] = 5.e-9
        # A region-local vertex id can have repeated VTK rows. Coordinates alone
        # never merge two distinct region-local ids, even at the same position.
        groups = vertex_rows(a, b, np.array([8, 8, 9, 9]), np.zeros((4,3)))
        self.assertEqual([g["rows"] for g in groups], [[1, 2], [3, 4]])
        self.assertTrue(all(g["tensor"] == "22" and g["disjoint"] for g in groups))
        b["Sigma_ij"][0, 1] = 6.e-9
        with self.assertRaisesRegex(ValueError, "Nonuniform"):
            vertex_rows(a, b, np.array([8, 8, 9, 9]), np.zeros((4,3)))

    def test_terms_can_reinforce_or_cancel(self):
        a, b = empty(), empty()
        b["Sigma_ij"][:, 0] = np.array([2., 2., 4., 1.6])*1.e-9
        b["Epsilon_ij"][:, 0] = np.array([2., 0., 2., .8])*1.e-9/200000.
        b["Epsilon_ij"][0, 3] = 2.e-9/200000.
        self.assertEqual(decompose(a, b, 200000.), dict(strain_term=3, residual_term=3,
                         strain_only=1, residual_only=1, both=1, neither=1))

    def test_no_invented_cross_host_matches(self):
        base = {"a/"+n for n in FACTORS} | {"b/"+n for n in FACTORS} | {"installed", "archive"}
        extra = {k+"/"+n for k in ("SkylakeX", "Sandybridge") for n in BUILDS}
        partial = plan(base | {"a/"+k for k in extra})
        self.assertEqual(sum(p[0]=="dispatch" for p in partial), 6)
        self.assertEqual(sum(p[0]=="between hosts" for p in partial), len(FACTORS))
        full = plan(base | {h+"/"+k for h in ("a","b") for k in extra})
        self.assertEqual(sum(p[0]=="dispatch" for p in full), 12)
        self.assertEqual(sum(p[0]=="between hosts" for p in full), len(FACTORS)+6)
        self.assertEqual([p for p in full if p[0]=="gate"], [("gate", "archive", "installed")])
        other = {k.replace("SkylakeX", "Zen") for k in extra}
        mixed = plan(base | {"a/"+k for k in extra} | {"b/"+k for k in other})
        self.assertEqual(sum(p[0]=="between hosts" for p in mixed), len(FACTORS)+3)
        self.assertEqual(sum(p[0]=="dispatch" for p in mixed), 12)
