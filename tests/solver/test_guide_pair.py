"""Portable controls for the read-only numerical comparison of two Windows packages."""
from unittest import TestCase

from guide_pair import CONTROL, FIX, RANKS, inspect_log, settings


class GuidePair(TestCase):
    def test_legacy_config_edits_are_limited(self):
        template = (FIX/'legacy.nml').read_text()
        self.assertEqual(settings('quick', 2), template)
        for n in RANKS:
            a = settings('quick', n)
            b = settings('edited', n)
            self.assertIn(f'mpi_processes = {n}', a)
            self.assertIn('time_steps = 200', b)
            self.assertEqual(b.replace('5.0000000000000000d7', '1.0000000000000000d8'), a)

    def test_control_is_separate_from_static(self):
        for n in RANKS:
            a, b, c = [settings(k, n) for k in ('P2A', 'P2B', 'control')]
            self.assertIn('quasi_static = 1', a)
            self.assertIn('transient = 0', b)
            self.assertNotIn('quasi_static', b)
            self.assertEqual(c.replace(CONTROL, 'transient = 0'), b)

    def test_unknown_inputs(self):
        for c, n in [('control', 1), ('edited', 3), ('p2', 4)]:
            with self.assertRaises(ValueError):
                settings(c, n)

    def test_missing_or_duplicate_step_and_rank_change(self):
        log = 'Active MPI processes: 2\nSTEP : 1\nSTEP : 2\nTOTAL PROCESSING TIME'
        self.assertTrue(inspect_log(log, 2, 2)['complete'])
        self.assertFalse(inspect_log(log, 4, 2)['complete'])
        self.assertFalse(inspect_log(log, 2, 3)['complete'])
        self.assertFalse(inspect_log(log.replace('STEP : 2', 'STEP : 1'), 2, 2)['complete'])

    def test_mumps_error_defeats_completion_message(self):
        result = inspect_log('Active MPI processes: 8\nINFOG(1) = -13\nCOMPLETED!\n'
                             'STEP : 1\nTOTAL PROCESSING TIME', 8, 1)
        self.assertFalse(result['complete'])
        self.assertEqual(result['infog1'], ['-13'])
