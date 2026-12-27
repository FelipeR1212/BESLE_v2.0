"""Check that the production gate cannot pass on a shifted or unlogged VTK."""
import math
import unittest

from regression import verify_datum


LOG = """ Static datum: mean-z (auto)
 Mean-Z relative RHS projection:   3.0850032100036813E-06
 Mean-Z residual against original RHS:   3.0850032100110314E-06
 Mean-Z residual against projected RHS:   1.6062220064152306E-15
 WARNING: mean-Z datum set before recovery. Absolute Z depends on this choice.
"""


class DatumTests(unittest.TestCase):
    def test_default_and_explicit(self):
        for mode in ("auto", "mean-z"):
            row = dict(mean_uz_m=1e-5)
            verify_datum(LOG.replace("(auto)", f"({mode})"), row, mode)
            self.assertEqual(row["mean_z"]["selection"], mode)
            self.assertLess(row["mean_z"]["projected"], 1e-10)
            self.assertGreater(row["mean_z"]["original"], 1e-6)

    def test_unexpected_or_untraced(self):
        verify_datum("", {}, None)
        for log in LOG.strip().splitlines():
            with self.subTest(log=log), self.assertRaises(ValueError):
                verify_datum(log, {}, None)
        for log in ("", LOG+LOG, LOG.replace("(auto)", "(mean-z)"),
                    LOG.replace("original RHS", "unknown")):
            with self.subTest(log=log), self.assertRaises(ValueError):
                verify_datum(log, dict(mean_uz_m=0), "auto")

    def test_bad_datum(self):
        for uz in (1.00001e-5, -1.1e-5, math.inf, math.nan):
            with self.subTest(uz=uz), self.assertRaises(ValueError):
                verify_datum(LOG, dict(mean_uz_m=uz), "auto")

    def test_residuals_are_separate(self):
        for value, replacement in (("3.0850032100036813E-06", "nan"),
                                   ("3.0850032100110314E-06", "0"),
                                   ("1.6062220064152306E-15", "2.1E-10"),
                                   ("1.6062220064152306E-15", "-1E-15"),
                                   ("1.6062220064152306E-15", "inf"),
                                   ("E-06", "E-05")):
            with self.subTest(value=value, replacement=replacement), self.assertRaises(ValueError):
                verify_datum(LOG.replace(value, replacement), dict(mean_uz_m=0.), "auto")


if __name__ == "__main__":
    unittest.main()
