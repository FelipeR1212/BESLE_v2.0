"""Controls for the VTK comparator used to assess numerical equivalence."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


class CompareVTK(unittest.TestCase):
    def test_numeric_fields(self):
        tool = Path(__file__).resolve().parents[2] / "tools/compare_vtk.py"
        with tempfile.TemporaryDirectory() as temp:
            ref, candidate = Path(temp) / "ref", Path(temp) / "out"
            ref.mkdir()
            candidate.mkdir()
            for left, right, expected in [
                ("1", "1.0D+0", True), ("1", "5", False),
                ("Inf", "NaN", False), ("NaN", "NaN", False),
                ("1", "-Infinity", False), ("1D999", "1D999", False),
                ("", "", False),
            ]:
                with self.subTest(left=left, right=right):
                    for directory, value in [(ref, left), (candidate, right)]:
                        text = f"POINTS 1 double\n{value} 0 0\n" if value else ""
                        (directory / "case.vtk").write_text(text)
                    run = subprocess.run(
                        [sys.executable, str(tool), str(ref), str(candidate)],
                        capture_output=True, text=True,
                    )
                    self.assertEqual(run.returncode, 0 if expected else 1, run.stderr)
                    self.assertEqual(json.loads(run.stdout)["status"], "passed" if expected else "failed")


if __name__ == "__main__":
    unittest.main()
