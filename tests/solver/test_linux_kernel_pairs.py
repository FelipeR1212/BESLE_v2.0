"""The comparison uses a process-local setting and retains both decisions."""
import unittest
from linux_kernel_pairs import selection, settings


class KernelPairTests(unittest.TestCase):
    def test_selection(self):
        flags={'avx','avx2','fma'}
        for native,second in [('Zen','Sandybridge'),('Cooperlake','Zen'),('SkylakeX','Zen')]:
            expected=[('auto',None,200),('alternate',second,200)]
            for slot in (1,2,3):
                self.assertEqual(selection(slot,native,flags),
                                 (expected[::-1] if slot==2 else expected)+[('fixed','Sandybridge',1)])
        for flag in flags:
            with self.assertRaises(ValueError):
                selection(1,'Cooperlake',flags-{flag})

    def test_child_only(self):
        env={'OPENBLAS_NUM_THREADS':'1','BESLE_STRESS_RECOVERY':'legacy'}
        self.assertEqual(settings(env,None),env)
        child=settings(env,'Zen')
        self.assertEqual(child,{**env,'OPENBLAS_CORETYPE':'Zen'})
        self.assertNotIn('OPENBLAS_CORETYPE',env)
        for values,kernel in [(env,'Cooperlake'),(env,'Haswell'),(child,None)]:
            with self.assertRaises(ValueError):
                settings(values,kernel)
