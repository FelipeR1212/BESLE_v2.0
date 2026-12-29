"""Small deterministic controls without archived ZIPs or a particular processor."""
from copy import deepcopy
from fractions import Fraction as Q
from unittest import TestCase

import numpy as np

from p0_host_fields import FIELDS, compare_hosts, measure
from p0_kernel_stages import integers
from p0_roundoff import SLOTS, changes, coefficient, count_rows, dyadic, increment, triangular


class GeometryChanges(TestCase):
    def setUp(self):
        self.mat = np.zeros((15,15))
        for i,slot in enumerate(SLOTS.values()):
            for index in slot:
                self.mat[index] = (-1)**i*(i+1.5)

    def test_nine_coefficients_both_directions(self):
        before = self.mat.copy()
        bounds = np.nextafter(self.mat,-np.inf),np.nextafter(self.mat,np.inf)
        variants = list(changes(self.mat,bounds))
        self.assertEqual(len(variants),18)
        self.assertEqual(len({p for values in SLOTS.values() for p in values}),27)
        for name,sign,old,new,q in variants:
            self.assertEqual(new,np.nextafter(old,sign*np.inf))
            self.assertEqual(coefficient(q,name),new)
            self.assertEqual(set(zip(*np.where(q!=self.mat))),set(SLOTS[name]))
        np.testing.assert_array_equal(before,self.mat)

    def test_one_sided_room_and_zero(self):
        high = self.mat.copy()
        for p in SLOTS['nx']:
            high[p] += 1.
        for p in SLOTS['eta_z']:
            self.mat[p] = 0.
            high[p] = 1.
        cases = [(k,d) for k,d,*_ in changes(self.mat,(self.mat,high))]
        self.assertEqual(cases,[('nx',1)])

    def test_constant_geometry(self):
        self.assertEqual(list(changes(self.mat,(self.mat,self.mat))),[])

    def test_mismatched_repeat_rejected(self):
        self.mat[7,5] += 1.
        with self.assertRaises(ValueError):
            coefficient(self.mat,'nx')

    def test_group_multiplicity(self):
        m = np.array([[True,True],[True,False],[False,False]])
        self.assertEqual(count_rows(m,np.array([5,6,3])),16)


class StageArithmetic(TestCase):
    def test_pivot_order_and_exact_solve(self):
        # P orders the rows as 2,0,1. Store L below the diagonal and U on and above it.
        lu = np.array([[3.,2.,4.],[.5,2.,-1.],[.25,-.75,7.]])
        u = np.triu(lu)
        l = np.tril(lu,-1)+np.eye(3)
        b = np.array([[1.,.125],[2.,3.],[-2.,1.]])
        original = (l@u)[[1,2,0]]
        x = triangular(lu,np.array([2,2,2]),b)
        a = np.vectorize(Q,otypes=[object])(original)
        np.testing.assert_array_equal(a@x,b)
        self.assertTrue(any(isinstance(i,Q) and i.denominator%2 for i in x.flat))

    def test_bad_pivots_and_singular(self):
        for m,p in [(np.eye(2),[0,0]),(np.eye(2),[2,1]),(np.zeros((2,2)),[0,1])]:
            with self.assertRaises(ValueError):
                triangular(m,p,np.ones((2,1)))

    def test_projection_with_cancellation(self):
        w = np.eye(3)
        a = np.ones((6,3))
        b = np.array([[2.**60,1.,1.],[1.,1.,1.],[-2.**60,3.,1.]])
        left = dyadic(integers(w),np.zeros_like(a))
        right = dyadic(integers(w),a,integers(b))
        expected = np.array([1./2e6,5./3e6,3./5e6])[:,None]
        np.testing.assert_array_equal(increment(left,right,[2,3,5]),np.repeat(expected,6,axis=1))

    def test_mixed_exponents(self):
        w = integers(np.eye(3))
        x = np.full((6,3),.125)
        y = x.copy()
        y[2,1] = np.nextafter(.125,np.inf)
        delta = increment(dyadic(w,x),dyadic(w,y),[1,5,3])
        self.assertEqual(np.count_nonzero(delta),1)
        self.assertEqual(delta[1,2],float(Q(1,2**55*5000000)))


class HostControls(TestCase):
    def setUp(self):
        host = dict(cpu='A',system='Windows',msmpi_version='v',msmpi={'sha256':'mpi'})
        programs = {'shipped-past':'x','shipped-now':'y','current-inverse':'z','current-balanced':'z'}
        jobs = dict(host=host, kernel='K', observed_modules=['lib'],
                    runs={k:dict(sha256=v) for k,v in programs.items()})
        self.jobs = dict(past=jobs,now=deepcopy(jobs))
        self.jobs['now']['host']['cpu'] = 'B'

    def test_matched_executables(self):
        self.assertEqual(compare_hosts(self.jobs)['programs']['shipped-past'],'x')

    def test_mismatches_fail(self):
        for k in ('current-inverse','shipped-past','shipped-now'):
            jobs = deepcopy(self.jobs)
            jobs['now']['runs'][k]['sha256'] = 'other'
            with self.assertRaises(ValueError):
                compare_hosts(jobs)
        self.jobs['now']['host']['msmpi']['sha256']='different'
        with self.assertRaises(ValueError):
            compare_hosts(self.jobs)

    def test_change_is_not_a_limit_violation(self):
        a = {k:np.zeros((3,3)) for k in FIELDS}
        b = deepcopy(a)
        b['Disp'][1,1] = 1e-18
        result = measure(a,b)
        self.assertEqual(result['Disp_changed'],1)
        self.assertLess(result['Disp_radii'],1.)
        self.assertEqual(result['Sigma_ij_changed'],0)
