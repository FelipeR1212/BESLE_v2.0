"""Checks for the P2 cardinality bounds and the native comparison."""
from fractions import Fraction as F
from itertools import combinations, permutations
import unittest

import numpy as np

from p2_envelope import bounds, inspect, LOW, HIGH, TARGET, ROUND_LOW, ROUND_HIGH
from p2_native_check import CENTER, rotation, undo, verify_setup, verify_mesh, FIXTURE, verify_log
from test_p2_sampling import vtk


class FiniteSampling(unittest.TestCase):
    def test_all_subsets_on_small_examples(self):
        for values in ([TARGET]*3+[F('4.91'), F('4.83'), F('4.87')],
                       [TARGET, F('4.9259'), F('4.89'), F('4.8')],
                       [ROUND_LOW, F('4.8')], [ROUND_HIGH,LOW]):
            result = bounds(reversed(values))
            choices = [(len(c), sum(c)/len(c), min(c)) for n in range(1,len(values)+1)
                       for c in combinations(values,n)]
            wide = max(n for n,v,_ in choices if LOW<=v<=HIGH)
            narrow = max(n for n,v,_ in choices if ROUND_LOW<=v<=ROUND_HIGH)
            mixed = max(v for _,v,m in choices if m!=max(values))
            self.assertEqual(result['max_rows_within_tolerance'],wide)
            self.assertEqual(result['max_rows_rounding_band'],narrow)
            self.assertEqual(result['best_including_nonpeak_um'], float(mixed))

    def test_boundary_and_row_order(self):
        values = [TARGET, 2*LOW-TARGET, 2*LOW-TARGET-F('1e-12')]
        for perm in permutations(values):
            stat = bounds(perm)
            self.assertEqual(stat['max_rows_within_tolerance'],2)
            self.assertEqual(stat['best_within_um'],float(LOW))
            self.assertLess(stat['best_one_more_um'],float(LOW))

    def test_close_runner_up_is_not_a_unique_explanation(self):
        r = bounds([TARGET,F('4.9259'),F('4.85')])
        self.assertFalse(r['only_peaks_can_round'])
        self.assertEqual(r['min_peak_weight_for_rounding'],0.)

    def test_weighted_bound_is_sharp(self):
        p,q = F('4.9256'), F('4.907')
        r = bounds([p,p,q,F('4.81')])
        w = (ROUND_LOW-q)/(p-q)
        self.assertEqual(float(w),r['min_peak_weight_for_rounding'])
        self.assertEqual(w*p+(1-w)*q,ROUND_LOW)
        self.assertTrue(r['only_peaks_can_round'])

    def test_reject_out_of_scope(self):
        for x in ([],[TARGET],[TARGET,TARGET],[F('4.91'),F('4.8')],[F('4.927'),F('4.9')]):
            with self.assertRaises(ValueError):
                bounds(x)

    def test_peak_is_never_used_for_acceptance(self):
        r = inspect(vtk(peak=True))
        self.assertEqual((r['peaks'],r['rows'],r['narrow_vertices']),(4,144,1))
        self.assertTrue(r['only_peaks_can_round'])
        self.assertFalse(r['mean_pass'])
        self.assertTrue(r['broad_full_face'])
        self.assertEqual(r['broad_rows'],144)

    def test_wrong_geometry(self):
        for v in (vtk(peak=True,corrupt=True), vtk(peak=True,scale=2.)):
            with self.assertRaises(ValueError):
                inspect(v)


class CoordinateFrames(unittest.TestCase):
    def test_three_rotations_and_identity(self):
        corner = np.array([.01,0,.01])
        expected = [[10,0,10],[10,0,0],[10,10,0],[10,10,10]]
        for k in range(4):
            q = rotation(k)
            self.assertEqual(np.linalg.det(q),1.)
            np.testing.assert_allclose((q@(corner-CENTER)+CENTER)*1000,expected[k],atol=1.e-12)
        with self.assertRaises(ValueError):
            rotation(4)

    def test_voigt_signs_and_point_translation(self):
        # +90 degrees about X maps (x,y,z) to (x,-z,y) for a free vector.
        f = {'POINTS':np.array([[.01,0.,0.]]),'Disp':np.array([[1.,-3.,2.]]),
             'sigma_VM':np.array([[5.]]),'Sigma_ij':np.array([[1.,3.,2.,-4.,6.,-5.]]),
             'Epsilon_ij':np.array([[1.,3.,2.,-4.,6.,-5.]])}
        a = undo(f,1)
        np.testing.assert_array_equal(a['Disp'],[[1,2,3]])
        np.testing.assert_array_equal(a['POINTS'],[[.01,0.,.01]])
        for name in ('Sigma_ij','Epsilon_ij'):
            np.testing.assert_array_equal(a[name],[[1,2,3,4,5,6]])
        np.testing.assert_array_equal(a['sigma_VM'],f['sigma_VM'])
        np.testing.assert_array_equal(f['Disp'],[[1,-3,2]])

    def test_normals_must_rotate_with_points(self):
        mesh = FIXTURE.read_bytes()
        verify_mesh(mesh,0)
        with self.assertRaises(ValueError):
            verify_mesh(mesh,1)
        lines = mesh.decode().splitlines()
        lines[294] = '0. 1. 0.'
        with self.assertRaises(ValueError):
            verify_mesh(('\n'.join(lines)+'\n').encode(),0)

    def test_fallback_must_be_logged(self):
        txt = b'8. Solver MUMPS\nSTEP : 1\nTOTAL PROCESSING TIME'
        verify_log(txt,'P2A',2,False)
        with self.assertRaises(ValueError):
            verify_log(txt,'P2B',2,False)

    def test_clamp_must_match(self):
        body = (FIXTURE.parent/'P2A.nml').read_text().splitlines()[2:-1]
        body = [line.replace(' = ',' = (/')+'/)' if 'box_face_' in line else line for line in body]
        s = '\n'.join(['MODULE Set_parameters','USE Global_variables','CONTAINS',
                        'SUBROUTINE Setup',*body,'END SUBROUTINE Setup','END MODULE Set_parameters'])
        verify_setup(s.encode(),'P2A')
        altered = s.replace('box_face_4 = (/0.0d0','box_face_4 = (/1.0d0')
        self.assertNotEqual(s,altered)
        with self.assertRaises(ValueError):
            verify_setup(altered.encode(),'P2A')


if __name__ == '__main__':
    unittest.main()
