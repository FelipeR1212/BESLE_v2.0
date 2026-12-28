"""Controls for the archived migration reader and independent LAPACK replays."""
from importlib.util import find_spec
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase, skipUnless

import numpy as np

from migration_factors import (METHODS, check_pair, checked_zip, dispatch_terms,
                               solve_one, sources, summary)


class ArchiveTests(TestCase):
    def test_six_pins_three_experiments(self):
        records = sources()
        self.assertEqual(len(records),6)
        self.assertEqual(len({r['run'] for r in records.values()}),3)
        for k,r in records.items():
            self.assertRegex(r['sha256'],r'^[0-9a-f]{64}$')
            self.assertTrue(r['name'].endswith('-'+k+'.zip'))

    def test_bad_zip_is_rejected_before_read(self):
        with TemporaryDirectory() as folder:
            item = sources()['local-linux']
            (Path(folder)/item['name']).write_bytes(b'truncated')
            with self.assertRaisesRegex(ValueError,'Archive identity'):
                checked_zip(Path(folder),'local-linux')

    def test_dispatch_order(self):
        got = dispatch_terms(4.,2.,3.,5.)
        self.assertEqual(got,dict(old_auto_to_fixed_MPa=-2.,fixed_migration_MPa=1.,
                                  new_fixed_to_auto_MPa=2.,total_MPa=1.))

    def test_summary_separates_matched_and_direct(self):
        rows = [dict(strict=True, status='failed', matched='passed', matched_identical=True),
                dict(strict=False,status='passed', matched='passed', matched_identical=False)]
        r = summary(rows,[],{},[])
        self.assertEqual(r['strict'],{'failed':1})
        self.assertEqual(r['migrations'],{'passed':1,'failed':1})
        self.assertEqual(r['matched'],{'passed':2})
        self.assertEqual(r['matched_strict_identical'],1)

    def test_wrong_comparator_result(self):
        field = {'Sigma_ij':np.ones((3,6))}
        report = dict(status='passed',tokens=18,violations=0,structural_errors=[],
                      files=1,relative_l2_error=0.)
        self.assertTrue(check_pair(field,field,report)['pasa'])
        for update in (dict(status='failed'),dict(tokens=17),dict(violations=1),
                       dict(files=2),dict(relative_l2_error=1.e-14),dict(structural_errors=['!'])):
            with self.assertRaisesRegex(ValueError,'Independent comparison'):
                check_pair(field,field,{**report,**update})


@skipUnless(find_spec('scipy') is not None,'SciPy needed for optional LAPACK experiment')
class FactorTests(TestCase):
    @staticmethod
    def example():
        a = np.eye(15)
        a[:6,6:12] = -8*np.eye(6)
        a[6:12,:6] = np.eye(6)
        a[6:12,6:12] = 0.
        x = np.arange(45,dtype=float).reshape(15,3)-20.
        return a, a@x, x

    def test_two_by_four_matrix(self):
        self.assertEqual(set(METHODS),{s+m for s in ('','rows-','columns-','scaled-')
                                       for m in ('inverse','direct')})
        a,b,expected = self.example()
        saved = a.copy(),b.copy()
        for method in METHODS:
            with self.subTest(method=method):
                x,v = solve_one(a,b,method)
                np.testing.assert_array_equal(x,expected)
                self.assertEqual(v is None,method.endswith('direct'))
                np.testing.assert_array_equal(a,saved[0])
                np.testing.assert_array_equal(b,saved[1])

    def test_row_and_column_normalization(self):
        a,b,x = self.example()
        for method in METHODS:
            scales = 2.**np.arange(15)[:,None]
            y,_ = solve_one(a*scales,b*scales,method)
            np.testing.assert_array_equal(y,x)

    def test_invalid_input(self):
        a,b,_ = self.example()
        for v in (np.nan,np.inf):
            b[2,1] = v
            with self.assertRaisesRegex(ValueError,'Local inputs'):
                solve_one(a,b,'direct')
        for invalid in ('balanced','scaled',''):
            with self.assertRaises(ValueError):
                solve_one(*self.example()[:2],invalid)

    def test_zero_stiffness(self):
        with self.assertRaisesRegex(ValueError,'Missing stiffness'):
            solve_one(np.eye(15),np.zeros((15,3)),'scaled-direct')

    def test_singular_system(self):
        a,b,_ = self.example()
        a[-1] = 0.
        for m in METHODS:
            with self.subTest(method=m), self.assertRaises(ValueError):
                solve_one(a,b,m)
