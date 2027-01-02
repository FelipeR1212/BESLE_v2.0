from hashlib import sha256
import os
import unittest
from unittest.mock import patch
import numpy as np

import p0_same_system as p


class RecordingTests(unittest.TestCase):
    def test_pair_retains_the_current_recovery_source(self):
        src=(p.ROOT/p.MODULE).read_text()
        old='\n'.join(('    REAL(8) :: trac(3), sigma_el(3,6)',
                       '    CALL DGETRF(M, N1, Mat, LDA, IPIV, INFO)',
                       '        x_el_aux = MATMUL(Mat,vec)','END SUBROUTINE gradient_u'))
        with patch.object(p,'PAST_HASH',p.digest(old.encode())):
            trial,extra=p.instrument(old,src)
            self.assertEqual(trial.count('CALL paired_p0('),1)
            self.assertLess(trial.index('local_a=Mat'),trial.index('CALL DGETRF'))
            self.assertIn(extra[len(p.DRIVER):],src)
            self.assertLess(extra.index('CALL recover_balanced'),extra.index("IF (mode=='balanced')"))
            self.assertLessEqual(max(map(len,extra.splitlines())),132)
            with self.assertRaises(ValueError):
                p.instrument(old,src+' ')
            with self.assertRaises(ValueError):
                p.instrument(old+' ',src)

    def test_strip_only_the_solution_and_inverse(self):
        x=np.arange(9+480*p.WIDTH,dtype='<f8')
        raw=x.tobytes()
        kept=np.frombuffer(p.inputs(raw),dtype='<f8')
        np.testing.assert_array_equal(kept[:9],x[:9])
        blocks=x[9:].reshape(480,p.WIDTH)
        np.testing.assert_array_equal(kept[9:].reshape(480,270),
                                      np.column_stack((blocks[:,:225],blocks[:,450:495])))
        for invalid in (raw[:-1],raw+b'x'):
            with self.assertRaises(ValueError):
                p.inputs(invalid)

    def test_numeric_step_order_and_missing_result(self):
        data=[dict(name=f'Results_{i}.vtk',sha256=p.digest(bytes([i]))) for i in range(1,201)]
        self.assertEqual(p.series_hash(data[::-1]),sha256(b''.join(sha256(bytes([i])).digest()
                                                                  for i in range(1,201))).hexdigest())
        for invalid in (data[:-1],data+[data[1]],data[1:]+data[1:2]):
            with self.assertRaises(ValueError):
                p.series_hash(invalid)

    def test_prevent_local_instrumentation(self):
        with patch.dict(os.environ,{'HOST_KIND':'local'}),self.assertRaises(ValueError):
            p.guard()
