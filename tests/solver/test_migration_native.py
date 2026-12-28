"""Fail closed if the paired local runs differ in their inputs."""
from unittest import TestCase
import numpy as np

from migration_native import changes, compare_runs, contributions, group_checks, locations, MODES, split, TRACED


class NativeDiagnostics(TestCase):
    @staticmethod
    def trace():
        return np.arange(9+480*315,dtype='<f8')

    def test_different_solution_keeps_input_bytes(self):
        a=self.trace()
        b=a.copy()
        b[9+270] *= -1
        self.assertEqual(split(a.tobytes())[0],split(b.tobytes())[0])
        self.assertFalse(np.array_equal(split(a.tobytes())[2],split(b.tobytes())[2]))

    def test_changed_weights_matrix_or_rhs(self):
        a=self.trace()
        for pos in (0,9,9+224,9+225,9+269,9+479*315+269):
            b=a.copy()
            b[pos] *= -1
            self.assertNotEqual(split(a.tobytes())[0],split(b.tobytes())[0])

    def test_nonfinite_and_truncated_traces(self):
        a=self.trace()
        with self.assertRaises(ValueError):
            split(a[:-1].tobytes())
        a[-1]=np.inf
        with self.assertRaises(ValueError):
            split(a.tobytes())

    def test_do_not_compare_different_systems(self):
        a=self.trace()
        data={k:a.tobytes() for k in TRACED}
        a[9+225] += 1.
        data['direct']=a.tobytes()
        with self.assertRaisesRegex(ValueError,'Different recorded equations'):
            group_checks({},dict.fromkeys(MODES),data,[],{},[],[])
        del data['balanced']
        with self.assertRaisesRegex(ValueError,'Missing local control'):
            group_checks({},dict.fromkeys(MODES),data,[],{},[],[])

    def test_changed_objects(self):
        self.assertEqual(changes({'a':1,'b':2},{'a':1,'b':3}),['b'])
        with self.assertRaises(ValueError):
            changes({'a':1},{'c':1})

    def test_vtk_bytes_are_distinct_from_numerical_status(self):
        a={'Disp':np.ones((2,3)), 'Sigma_ij':np.ones((2,6))}
        b={k:v.copy() for k,v in a.items()}
        r=compare_runs({},'example',(a,'first'),(b,'second'))
        self.assertTrue(r['passed'])
        self.assertFalse(r['identical'])
        b['Sigma_ij'][0,0] += .1
        r=compare_runs({},'example',(a,'first'),(b,'second'))
        self.assertFalse(r['passed'])
        self.assertEqual(r['over'],1)

    def test_equal_counts_can_hide_a_new_failure(self):
        a={k:np.ones((2,w)) for k,w in (('Disp',3),('Sigma_ij',6),('Epsilon_ij',6),('sigma_VM',1),('POINTS',3))}
        b={k:v.copy() for k,v in a.items()}
        c={k:v.copy() for k,v in a.items()}
        b['Sigma_ij'][0,2] += .1
        c['Sigma_ij'][1,2] += .1
        old=locations((a,'a'),(b,'b'))
        new=locations((a,'a'),(c,'c'))
        self.assertEqual(len(old),len(new))
        self.assertEqual(old-new,{('Sigma_ij',1,3)})
        self.assertEqual(new-old,{('Sigma_ij',2,3)})

    def test_signed_contributions(self):
        result=contributions([1.,1.,1.,1.,-5.,-2.,1.,2.])
        self.assertEqual(result['total'],1.)
        self.assertEqual(result['scale_at_inverse'],-6.)
        self.assertEqual(result['solution_at_scale'],3.)
        self.assertEqual(result['current_rebuild'],1.)
        with self.assertRaises(ValueError):
            contributions([0.,1.])
