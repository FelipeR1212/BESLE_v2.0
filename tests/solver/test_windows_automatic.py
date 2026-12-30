"""Automatic launch checks require preserved outputs and the installed Standard profile."""
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase
from windows_automatic import HELPER, quick_failure, snapshot, verify_history


class AutomaticTests(TestCase):
    def test_diagnostic_does_not_mask_unknown_or_completed_runs(self):
        log='Call package for solution.\njob aborted:\n[1] process exited without calling finalize\n'
        for signal in ('0xc0000005','0xc0000409'):
            self.assertEqual(quick_failure(log+'exit code '+signal),signal)
        self.assertEqual(quick_failure(log+'SIGSEGV: Segmentation fault'),'SIGSEGV')
        for bad in (log+'exit code 0xc00004090',log+'exit code 0x12345678',
                    log.replace('[1]','[0]')+'exit code 0xc0000409',
                    log+'TOTAL PROCESSING TIME\nexit code 0xc0000005'):
            with self.assertRaises(ValueError):
                quick_failure(bad)

    def test_only_one_local_setting_is_cleared(self):
        body=HELPER.read_text(encoding='ascii').lower().splitlines()
        self.assertIn('setlocal enableextensions disabledelayedexpansion',body)
        self.assertEqual([x for x in body if x.startswith('set ')],
                         ['set "openblas_coretype="','set "besle_auto_exit=%errorlevel%"'])
        self.assertEqual([x for x in body if x.startswith('call ')],
                         ['call ".\\run-this-simulation.cmd"'])
        self.assertIn('exit /b %besle_auto_exit%',body)
        self.assertNotIn('setx',' '.join(body))

    def test_missing_or_changed_previous_output_is_rejected(self):
        with TemporaryDirectory() as d:
            p=Path(d)
            self.assertEqual(verify_history(p,[]),[])
            a=p/'history'/'20261229-104224'
            (a/'Results').mkdir(parents=True)
            for file in ('BESLE.log','BESLE-used.nml','Results/run_parameters.txt'):
                (a/file).write_text(file)
            saved=snapshot(a)
            self.assertEqual(verify_history(p,[saved]),[a.name])
            with self.assertRaises(ValueError):
                verify_history(p,[])
            (a/'BESLE.log').write_text('changed')
            with self.assertRaises(ValueError):
                verify_history(p,[saved])
            (a/'BESLE.log').write_text('BESLE.log')
            (a/'Results/Results_1.vtk').write_text('unexpected')
            with self.assertRaises(ValueError):
                verify_history(p,[saved])
