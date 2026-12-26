"""Offline coverage for runtime identity and the diagnostic P0 comparison."""
import math
import unittest

import numpy as np

from candidate_runtime import kernel, sample
from replay_accuracy import aggregate, expected_mask, partial_prefix


class ReplayChecks(unittest.TestCase):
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
