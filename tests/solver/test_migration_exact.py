"""Validation of recorded one-step local systems. No solver or network needed."""
from pathlib import Path
import unittest

import numpy as np

from migration_exact import error, read_block
from migration_probe import F90, instrument

SOURCE = Path(__file__).resolve().parents[2] / F90


class TraceChecks(unittest.TestCase):
    def test_probe_copies_before_solving(self):
        original = SOURCE.read_text()
        result = instrument(original)
        self.assertEqual(result.count("CALL recover_balanced("), 2)
        self.assertIn("balanced=original\n    rhs3=raw\n    CALL recover_balanced(balanced,rhs3,el)", result)
        self.assertEqual(original.split("SUBROUTINE recover_balanced(matrix,rhs,el)", 1)[1],
                         result.split("SUBROUTINE recover_balanced(matrix,rhs,el)", 1)[1])
        self.assertLess(result.index("original=Mat"), result.index("CALL DGETRF("))
        self.assertEqual(result.count("WRITE(94) original(7:15,:),raw(7:15,:),previous,rhs3"), 1)

    def test_instrumentation_rejects_ambiguous_target(self):
        original = SOURCE.read_text()
        with self.assertRaises(ValueError):
            instrument(original + "\nEND SUBROUTINE gradient_u\n")

    def test_fortran_layout_and_corruption(self):
        raw = np.arange(99+480*252, dtype="<f8")
        h, interp, block = read_block(raw.tobytes())
        self.assertEqual((h[1, 0], h[0, 1], interp[2, 2], block[1, 1]), (1, 6, 98, 352))
        with self.assertRaises(ValueError):
            read_block(raw[:-1].tobytes())
        raw[-1] = float("nan")
        with self.assertRaises(ValueError):
            read_block(raw.tobytes())

    def test_boundary_counts_and_shapes(self):
        ref = np.array([0., 100., 0.])
        sample = np.array([1.e-9, 100.+1.e-4, np.nextafter(1.e-9, np.inf)])
        result = error(ref, sample)
        self.assertEqual((result["over"], result["values"]), (1, 3))
        with self.assertRaises(ValueError):
            error(ref, sample[:2])
        with self.assertRaises(ValueError):
            error(ref, np.array([np.inf, 0., 0.]))


if __name__ == "__main__":
    unittest.main()
