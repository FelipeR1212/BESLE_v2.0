"""Check that historical replay never supplies the normal migration result."""
import os
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase
from unittest.mock import patch

from strict_project import CASES, environment, inputs, inspect_log, migrate, prepare, verdict


class ProjectTests(TestCase):
    def test_current_environment_has_no_inherited_override(self):
        with patch.dict(os.environ, {'BESLE_DRM_MASS':'inverse', 'BESLE_MAX_STEPS':'1',
                                    'BESLE_CONFIG_FILE':'external', 'BESLE_STRESS_RECOVERY':'legacy',
                                    'OPENBLAS_CORETYPE':'other'}):
            now = environment('auto-blas','current',200)
            self.assertNotIn('OPENBLAS_CORETYPE', now)
            self.assertFalse(any(k.startswith('BESLE_') for k in now))
            old = environment('auto-blas','replay',200)
            self.assertEqual(old['BESLE_DRM_MASS'], 'inverse')
            self.assertEqual(old['BESLE_STRESS_RECOVERY'], 'legacy')
            self.assertEqual(os.environ['BESLE_MAX_STEPS'], '1')
            self.assertEqual(os.environ['OPENBLAS_CORETYPE'], 'other')

    def test_fixed_kernel_and_first_step_are_explicit(self):
        for case in CASES:
            env = environment(case,'current',1)
            self.assertEqual(env['BESLE_MAX_STEPS'], '1')
            self.assertEqual(env.get('OPENBLAS_CORETYPE'), None if case == 'auto-blas' else 'Sandybridge')
            self.assertEqual(env['OPENBLAS_NUM_THREADS'],'1')
        with self.assertRaises(ValueError):
            environment('legacy','replay',2)

    def test_input_templates(self):
        for case in CASES:
            a,b = (inputs(case, flag) for flag in (True,False))
            self.assertEqual(a['BESLE.nml'] == b['BESLE.nml'], case == 'legacy')
            for d in (a,b):
                self.assertIn(b'time_steps = 200',d['BESLE.nml'])
                self.assertIn(b'1.0000000000000000d8' if case == 'legacy' else
                              b'5.0000000000000000d7', d['BESLE.nml'])
            self.assertEqual(inputs('half',True),inputs('auto-blas',True))

    def test_log_rejects_partial_mixed_and_wrong_methods(self):
        log = ('Core: Sandybridge\n'*2+'Active MPI processes: 2\nStress recovery: legacy inverse\n'
               'STEP : 1\nTOTAL PROCESSING TIME')
        self.assertEqual(inspect_log(log, 'legacy','replay',1),'Sandybridge')
        for value in (log+'\nSTEP : 1',log+'\nINFOG(1) = -13',log.replace('Sandybridge','Zen',1),
                      log.replace('legacy inverse','balanced DGESV'),log+' DRM mass ordered solve'):
            with self.assertRaises(ValueError):
                inspect_log(value,'legacy','replay',1)
        with self.assertRaises(ValueError):
            inspect_log(log, 'half','current',1)

    def test_refuse_in_place_work_and_reused_outputs(self):
        with TemporaryDirectory() as tmp:
            p = Path(tmp)
            with self.assertRaises(FileExistsError):
                prepare(p, {})
            for path in (p,p/'new'):
                with self.assertRaisesRegex(ValueError, 'outside the archive'):
                    migrate(p,path,Path(__file__),Path(__file__),'half',1)

    def test_fail_closed_on_default_mismatch(self):
        yes,no = dict(status='passed'),dict(status='failed')
        self.assertEqual(verdict(dict(current=no,replay=yes)),1)
        self.assertEqual(verdict(dict(current=yes,replay=no)),1)
        self.assertEqual(verdict(dict(current=yes,replay=yes)),0)
        with self.assertRaises(ValueError):
            verdict(dict(replay=yes))
