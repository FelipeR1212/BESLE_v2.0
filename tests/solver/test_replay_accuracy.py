"""Offline coverage for runtime identity and the diagnostic P0 comparison."""
import math
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from zipfile import ZipFile

import numpy as np

from candidate_runtime import kernel, sample
from candidate_pairs import canonical
from profile_matrix import check_series
from published_p2 import past_failure
from replay_accuracy import aggregate, expected_mask, partial_prefix


class ReplayChecks(unittest.TestCase):
    def test_only_mpi_count_can_change(self):
        two = b"&BESLE_CONFIG\r\n mpi_processes = 2,\r\n transient = 0\r\n/\r\n"
        eight = two.replace(b"= 2,", b"= 8,").replace(b"\r", b"")
        self.assertEqual(canonical(two, 2), canonical(eight, 8))
        self.assertNotEqual(canonical(two, 2), canonical(eight.replace(b"= 0", b"= 1"), 8))
        for invalid in (eight, two+two, two.replace(b"= 2,", b"= 20,")):
            with self.assertRaises(ValueError):
                canonical(invalid, 2)

    def test_one_step_chooses_the_correct_result(self):
        with TemporaryDirectory() as tmp, ZipFile(Path(tmp)/"quick.zip", "w") as z:
            z.writestr("Results/Results.vtk", b"static")
            with self.assertRaisesRegex(ValueError, "VTK inventory"):
                check_series("P0-Quick", {"w":(z, "Results/", None)}, 1440, 1, Path(tmp), numbered=True)

    def test_legacy_error_does_not_count_as_success(self):
        info = dict(exit=1, infog1=["-13"], vtk=[])
        log = "INFOG(1)= -13\n ...COMPLETED!"
        self.assertTrue(past_failure(info, log, [])["completed_marker_after_error"])
        self.assertFalse(past_failure(info, "COMPLETED!\nINFOG(1)=-13", [])["completed_marker_after_error"])
        for item, text, files in ((info, log, ["Results.vtk"]), (info, log+"TOTAL PROCESSING TIME", []),
                                  ({**info,"exit":0}, log, []), (info,"INFOG(1)=-130", [])):
            with self.assertRaises(ValueError):
                past_failure(item, text, files)

    def test_step_and_region_indexing(self):
        entry = dict(step=200, component=6, region=10, rows="1439,1440", multiplicity=2)
        mask = expected_mask([entry])
        self.assertEqual(mask.sum(), 2)
        self.assertTrue(np.all(mask[199, -2:, 5]))
        for change in (dict(rows="0,1"), dict(rows="1440,1440"), dict(region=1),
                       dict(step=0), dict(component=7), dict(multiplicity=1)):
            with self.assertRaises(ValueError):
                expected_mask([{**entry, **change}])
        with self.assertRaises(ValueError):
            expected_mask([entry, entry])

    def test_partial_runs_are_not_substitutes_for_all_steps(self):
        files = [f"edited/Results/Results_{i}.vtk" for i in range(1, 201)]
        self.assertEqual(partial_prefix(files[51::-1]), 52)
        for invalid in (files, [], files[1:23], files[:4]+files[:1], files[1:]+["Results_1.vtk"]):
            with self.assertRaises(ValueError):
                partial_prefix(invalid)

    def test_global_norm_does_not_average_step_norms(self):
        rows = [dict(suma_error2=1., suma_ref2=1., L2=1., excesos=1, total=4),
                dict(suma_error2=0., suma_ref2=99., L2=0., excesos=0, total=4)]
        self.assertEqual(aggregate(rows), dict(steps=2, values=8, violations=1, global_l2=0.1, max_step_l2=1.))
        for bad in ([], [{**rows[0], "suma_ref2": 0.}], [{**rows[0], "suma_error2": math.inf}]):
            with self.assertRaises(ValueError):
                aggregate(bad)

    def test_core_count_and_consistency(self):
        self.assertEqual(kernel("Core: Zen\nCore: Zen\n", 2), "Zen")
        for invalid in ("", "Core: Zen", "Core: Zen\nCore: Cooperlake", "Core: Zen\n"*3):
            with self.assertRaises(ValueError):
                kernel(invalid, 2)

    def test_every_sampled_process_must_load_the_expected_libraries(self):
        dlls = {name: str(i) for i, name in enumerate(("msmpi.dll","libopenblas.dll","libmumps-dmo.dll",
                                                        "libscalapack.dll"))}
        mods = {k: dict(name=k, sha256=v) for k,v in dlls.items()}
        seen = dict(exit=0, binary={"sha256":"test"}, rank_modules={k:list(mods) for k in ("12", "35")},
                    modules=mods)
        self.assertEqual(sample(seen, "test", 2, dlls), dlls)
        with self.assertRaises(ValueError):
            sample(seen, "test", 2, {**dlls, "msmpi.dll":"different"})
        with self.assertRaises(ValueError):
            sample(seen, "test", 4, dlls)
        with self.assertRaises(ValueError):
            sample(seen, "other", 2, dlls)
        seen["rank_modules"]["12"].pop()
        with self.assertRaises(ValueError):
            sample(seen, "test", 2, dlls)


if __name__ == "__main__":
    unittest.main()
