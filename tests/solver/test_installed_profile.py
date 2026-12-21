"""Negative controls for installed binary identity and paired CPU diagnostics."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from installed_profile import verify, digest
from installed_dispatch import half_input, trial_pairs, verify_run
from acceptance import installed_profiles

ROOT = Path(__file__).resolve().parents[2]


class Installer(unittest.TestCase):
    def test_profile_and_identity(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            stage, build, app = root / "stage", root / "build", root / "app"
            out = root / "corrected"
            out.mkdir()
            for folder in (stage, build / "bin", app):
                folder.mkdir(parents=True)
                (folder / "BESLE.exe").write_bytes(b"fixture")
            cmake = ROOT / "CMakeLists.txt"
            sources = cmake.read_text().split("set(BESLE_SOURCES", 1)[1].split(")", 1)[0].split()
            commands = [dict(file=src,command=f"mpifort -O3 -fno-fast-math -ffp-contract=off -c {src} "
                             f"-o CMakeFiles/BESLE.dir/{src}.obj") for src in sources]
            database = build / "compile_commands.json"
            database.write_text(json.dumps(commands))
            original = digest(app / "BESLE.exe")
            verify(build, stage, app, out, original, cmake)
            checks = {}
            installed_profiles(root, root, original, checks)
            self.assertEqual(checks["package/profile"]["status"], "passed")
            self.assertEqual(checks["installed-kernel/provenance"]["status"], "missing")
            installed_profiles(root, root, "wrong", checks)
            self.assertEqual(checks["package/profile"]["status"], "failed")
            (app / "BESLE.exe").write_bytes(b"changed")
            with self.assertRaisesRegex(ValueError, "Solver changed"):
                verify(build, stage, app, out, original, cmake)
            commands[0]["command"] += " -ffast-math"
            database.write_text(json.dumps(commands))
            with self.assertRaisesRegex(ValueError, "Unexpected strict command"):
                verify(build, stage, app, out, original, cmake)

    def test_kernel_observation(self):
        template = (ROOT / "BESLE_ROOT/BESLE.nml").read_text()
        self.assertEqual(len(set(trial_pairs())), 7)
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            result = root / "Results"
            result.mkdir()
            (result / "Results_1.vtk").write_text("fixture")
            (result / "run_parameters.txt").write_text(
                "Active MPI processes: 4\nSteps scheduled: 1\nOPENBLAS_CORETYPE: Sandybridge\nBOX_FACE_2= 5.0E7, 1\n")
            for name in ("BESLE.nml", "BESLE-used.nml"):
                (root / name).write_text(half_input(template, 4))
            env = dict(OPENBLAS_CORETYPE="Sandybridge", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", OMP_NUM_THREADS="1")
            log = root / "BESLE.log"
            log.write_text("Core: Sandybridge\n" * 4, encoding="utf-16")
            profile = result / "numerical-profile.json"
            expected = dict(profile="Standard", stress_recovery="balanced",
                            drm_mass_solves=10, drm_ordered_solves=10)
            with self.assertRaises(FileNotFoundError):
                verify_run(root, 4, env)
            for key, wrong in (("profile", "Reproducible"), ("stress_recovery", "legacy"),
                               ("drm_mass_solves", 9), ("drm_ordered_solves", 0)):
                with self.subTest(field=key):
                    profile.write_text(json.dumps({**expected, key: wrong}))
                    with self.assertRaisesRegex(ValueError, "Missing standard regional solves"):
                        verify_run(root, 4, env)
            profile.write_text(json.dumps(expected))
            self.assertEqual(verify_run(root, 4, env)["observed_kernels"], ["Sandybridge"])
            for changed in ("Core: Zen", ""):
                log.write_text(changed, encoding="utf-16")
                with self.assertRaises(ValueError):
                    verify_run(root, 4, env)


if __name__ == "__main__":
    unittest.main()
