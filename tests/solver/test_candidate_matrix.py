"""Offline failure cases for the installed 2/4/8-process matrix."""
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
from zipfile import ZipFile

import numpy as np

from candidate_matrix import (EDIT, GRID, QUICK, REPLAY, WINDOWS8, check_error, check_log,
                              check_profile, diagnostics, names, verify_replay)
from installed_p0 import BUILD, ENGINE, SETUP, SOURCE, config, invoke, validate


class MatrixChecks(unittest.TestCase):
    def test_input_changes_are_limited(self):
        initial = (SOURCE / "BESLE.nml").read_text()
        for n in (2, 4, 8):
            base = config(initial, n, True)
            self.assertEqual(base.replace(f"mpi_processes = {n}", "mpi_processes = 2"), initial)
            edited = config(initial, n, False)
            self.assertEqual(edited.replace("5.0000000000000000d7", "1.0000000000000000d8"), base)
            with self.assertRaises(ValueError):
                config(edited, n, True)
        with self.assertRaises(ValueError):
            config(initial, 1, True)

    def test_quick_is_separate_from_edited(self):
        self.assertEqual(len(set(GRID)), 19)
        self.assertEqual(names(QUICK), ["Results_1.vtk"])
        self.assertEqual(len(names(EDIT)), 200)
        self.assertEqual(len(names("P3")), 50)
        self.assertEqual(len(names("transient3")), 3)

    def test_wrong_rank_or_incomplete_log(self):
        params = "! Active MPI processes: 4\n! Steps scheduled: 2\n"
        log = params + "STEP : 1\nSTEP : 2\nTOTAL PROCESSING TIME"
        check_log(log, params, 4, 2)
        for wrong in (log.replace("4", "8"), log.replace("STEP : 2", "STEP : 1"),
                      log.replace("STEP : 2", ""), log+" MUMPS ERROR", log+" Message truncated"):
            with self.assertRaises(ValueError):
                check_log(wrong, params, 4, 2)

    def test_profile_binding(self):
        entry = dict(profile="Standard", mpi_processes=4, executable_sha256=ENGINE.upper(),
                     stress_recovery="balanced", drm_mass_solves=10, drm_ordered_solves=10)
        check_profile(entry, EDIT, 4)
        for bad in (dict(executable_sha256="0"*64), dict(mpi_processes=2),
                    dict(profile="StaticFront"), dict(drm_ordered_solves=9)):
            with self.assertRaises(ValueError):
                check_profile({**entry, **bad}, EDIT, 4)

    def test_fixed_run_cannot_be_counted_as_standard(self):
        p = dict(profile="Reproducible", mpi_processes=8, executable_sha256=ENGINE,
                 stress_recovery="balanced", drm_mass_solves=10, drm_ordered_solves=10,
                 local_cpus=4, transient_single_block=True, transient_reuses=199,
                 observed_kernels=["Sandybridge"])
        check_profile(p, EDIT, 8, True)
        with self.assertRaises(ValueError):
            check_profile(p, EDIT, 8)
        for bad in (dict(transient_reuses=198), dict(observed_kernels=["Zen"]), dict(profile="Standard")):
            with self.assertRaises(ValueError):
                check_profile({**p, **bad}, EDIT, 8, True)

    def test_reject_wrong_installation_or_missing_previous_run(self):
        with TemporaryDirectory() as tmp:
            for broken in ("", "installer", "history", "load", "spin", "unrelated"):
                host = dict(commit=REPLAY, product=BUILD, installer_sha256=SETUP, ranks=8,
                            binary={"sha256": ENGINE})
                if broken == "spin":
                    host.update(commit=WINDOWS8, msmpi_progress_spin_limit="0")
                if broken == "unrelated":
                    host["commit"] = "other"
                if broken == "installer":
                    host["installer_sha256"] = "1"*64
                with ZipFile(Path(tmp) / "run.zip", "w") as z:
                    key = sha256(b"sample").hexdigest()
                    z.writestr("host.json", json.dumps(host))
                    z.writestr("quick/BESLE.nml", b"sample")
                    z.writestr("quick/files.json", '[{"sha256":"before"}]')
                    z.writestr("edited/files.json", json.dumps([dict(sha256="before" if broken == "load" else "after")]))
                    z.writestr("history.json", json.dumps(dict(quick={"sha256":"before"},
                              config={"sha256": "mismatch" if broken == "history" else key})))
                with ZipFile(Path(tmp) / "run.zip") as z:
                    if broken:
                        with self.assertRaises(ValueError):
                            verify_replay(z, 8, True, ENGINE)
                    else:
                        self.assertEqual(verify_replay(z, 8, True, ENGINE), REPLAY)

    def test_no_success_after_error(self):
        data = dict(ranks=8, binary=ENGINE, check_passed=True, solver_success=False,
                    false_success=False, vtk=0, exit=1, infog1=-90)
        log = "Assembly COMPLETED!\nMUMPS ERROR (JOB=6): INFOG(1)= -90\nBESLE ABORTED."
        console = log + "\nMPI exited with code 1. The simulation failed. Check BESLE.log."
        check_error(data, log, console, 8)
        for wrong in (dict(exit=0), dict(vtk=1), dict(infog1=-1), dict(solver_success=True)):
            with self.assertRaises(ValueError):
                check_error({**data, **wrong}, log, console, 8)
        for altered in (console+" COMPLETED!", console+" TOTAL PROCESSING TIME",
                        console.replace("The simulation failed", "Run completed successfully.")):
            with self.assertRaises(ValueError):
                check_error(data, log, altered, 8)

    def test_deformed_selector_does_not_replace_initial_face(self):
        points = np.zeros((144, 3))
        points[:, 0] = 1.
        disp = np.zeros_like(points)
        disp[:, 0] = 1/2100
        disp[0, 0] += 2.e-6
        row = diagnostics("static_tension_disp", {"POINTS": points+disp, "Disp": disp})
        self.assertEqual((row["initial_samples"], row["deformed_samples"]), (144, 1))
        self.assertFalse(row["same_samples"])
        self.assertAlmostEqual(row["max_prescribed_error_m"], 2.e-6)

    def test_correct_shear_means_can_coexist_with_invalid_translation(self):
        disp = np.array([[0., 0., 1.e7]])
        s, e = np.zeros((1, 6)), np.zeros((1, 6))
        s[0, 5], e[0, 5] = 210./2.6, .0005
        row = diagnostics("static_shear", dict(POINTS=disp, Disp=disp, Sigma_ij=s, Epsilon_ij=e))
        self.assertEqual((row["stress_relative_error"], row["strain_relative_error"]), (0., 0.))
        self.assertEqual(row["z_mean_m"], 1.e7)

    def test_quick_requires_the_actual_vtk(self):
        with TemporaryDirectory() as tmp:
            folder = Path(tmp)
            result = folder / "Results"
            result.mkdir()
            (result / "run_parameters.txt").write_text(
                "! Active MPI processes: 2\n! Steps scheduled: 1\n TIME_STEPS=200,\n BOX_FACE_2=1.0D8,\n")
            (folder / "BESLE.log").write_text("STEP : 1\nTOTAL PROCESSING TIME\n")
            with self.assertRaisesRegex(ValueError, "VTK inventory"):
                validate(folder, 2, True, False)

    def test_runner_keeps_command_status_and_timeout(self):
        with TemporaryDirectory() as d:
            log = Path(d) / "process.log"
            invoke([sys.executable, "-c", "print(42)"], d, os.environ, log, 10)
            self.assertEqual(log.read_text().strip(), "42")
            with self.assertRaises(subprocess.CalledProcessError) as caught:
                invoke([sys.executable, "-c", "raise SystemExit(3)"], d, os.environ, log, 10)
            self.assertEqual(caught.exception.returncode, 3)
            with self.assertRaises(subprocess.TimeoutExpired):
                invoke([sys.executable, "-c", "import time; time.sleep(10)"], d, os.environ, log, .1)


if __name__ == "__main__":
    unittest.main()
