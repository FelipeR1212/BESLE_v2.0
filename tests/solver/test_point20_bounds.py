"""Independent, small controls for the P0 input box and P2 norm bound."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from acceptance import TOLERANCE
from audit_e945c4c.lectura import salida
from p0_input_box import assess, enclose, read_block, signed_gap
from p2_joint_check import check_installed, check_linux, necessary_norm_squared
from point20_crosscheck import pins, reconcile
from test_p2_sampling import vtk


class LocalBox(unittest.TestCase):
    def test_independent_extremes(self):
        a = np.array([[3., -1.], [0.5, 5.]])
        da = np.array([[0.25, 0.125], [0.125, 0.25]])
        b = np.array([[1.], [2.]])
        db = np.array([[0.125], [0.25]])
        x, radius, q = enclose([a, a+da], [b, b-db], [2, 1])
        self.assertTrue(0 < q < 1)
        # Every sign combination, including unobserved combinations. Solve
        # directly with 2x2 determinants, independently of the enclosure.
        for signs in product((-1, 1), repeat=6):
            p, r, s, t = map(Q, a.ravel()+da.ravel()*signs[:4])
            u, v = map(Q, b.ravel()+db.ravel()*signs[4:])
            det = p*t-r*s
            values = ((u*t-v*r)/det, (v*p-u*s)/det)
            for j, value in enumerate(values):
                self.assertLessEqual(abs(value-x[j, 0]), radius[j, 0])

    def test_zero_spread_and_contact(self):
        x, radius, q = enclose([np.diag([3., 7.])], [np.eye(2)], [1, 1])
        self.assertEqual(x[0, 0], Q(1, 3))
        self.assertTrue(np.all(radius == 0) and q == 0)
        self.assertEqual(signed_gap(0, Q(1, 4), 1, Q(3, 4)), 0)

    def test_cannot_certify_a_singular_box(self):
        with self.assertRaisesRegex(ValueError, "contractive"):
            enclose([np.eye(2), 2*np.eye(2)], [np.eye(2)], [1, 1])

    def test_candidate_must_cover_entire_box(self):
        d = assess(Q(0), Q(1), Q(1), Q(1, 10**8))
        self.assertTrue(d["disjoint"])
        self.assertFalse(d["candidate_covers_box"])
        self.assertEqual(d["limit_MPa"], TOLERANCE["atol"])

    def test_both_fortran_layouts(self):
        for mode, width in (("history", 540), ("standard", 315)):
            raw = np.arange(9+480*width, dtype="<f8")
            w, a, b, x = read_block(raw.tobytes(), mode)
            self.assertEqual(w[2, 1], 7)
            self.assertEqual(a[1, 2, 3], 9+width+3*15+2)
            self.assertEqual(b[3, 5, 1], 9+4*width-90+15+5)
            self.assertEqual(x[-1, -1, -1], len(raw)-1)
            raw[-1] = np.nan
            with self.assertRaises(ValueError):
                read_block(raw.tobytes(), mode)


class JointMeans(unittest.TestCase):
    def test_equality_and_relaxation(self):
        g, a = Q(5, 100), Q(2, 100)
        exact = 2*(96*a*a + 48*(3*g-2*a)**2)
        self.assertEqual(necessary_norm_squared(g, a, 0), exact)
        self.assertLess(necessary_norm_squared(g, a, Q(1, 10**4)), exact)
        self.assertEqual(necessary_norm_squared(-1, 1, 0), 0)

    def test_fixture_and_inconclusive_case(self):
        info = check_installed(vtk(peak=True))
        self.assertAlmostEqual((2*info["surface96_um"]+info["adjacent48_um"])/3,
                               info["sample_um"])
        self.assertEqual(info["guide_status"], "failed")
        self.assertTrue(check_linux(vtk())["excluded_by_l2_and_means"])
        weak = check_linux(vtk(end_displacement=4.87e-6))
        self.assertFalse(weak["excluded_by_l2_and_means"])
        self.assertLess(weak["squared_ratio_lower"], 1)

    def test_two_means_alone_can_coexist(self):
        # Artificial discontinuous rows. No BESLE run or modified archive.
        lines = vtk(end_displacement=4.86e-6).decode().splitlines()
        start = lines.index("POINTS 576 double")+1
        disp = lines.index("Disp 3 576 double")+1
        changed = 0
        for i in range(0, 576, 3):
            xs = [float(lines[start+i+k].split()[0]) for k in range(3)]
            if min(xs) > .01:
                continue
            for j, x in enumerate(xs, i):
                if x > .01:
                    _, y, z = lines[start+j].split()
                    lines[start+j] = f"{.01+5.e-6} {y} {z}"
                    lines[disp+j] = "5.e-6 0 0"
                    changed += 1
        self.assertEqual(changed, 48)
        raw = "\n".join(lines).encode()
        status = check_installed(raw)
        self.assertEqual((status["guide_status"], status["area_status"]), ("passed", "passed"))
        self.assertEqual(check_linux(raw)["required_norm_lower_mixed_units"], 0.)

    def test_bad_input_rejected(self):
        for bad in (vtk(corrupt=True), vtk(scale=2.), vtk().replace(b"2.3\n", b"2.3 42\n")):
            with self.assertRaises(ValueError):
                check_linux(bad)


class Reconciliation(unittest.TestCase):
    def test_count_alone_does_not_match_a_site(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            gate = root/"gate"
            checks = {str(i):dict(status="passed") for i in range(108)}
            checks["P0/runtime-edit/modified-results"] = dict(status="failed", violations=2)
            salida(gate/"acceptance.json", dict(checks=checks, status="blocked",
                                               tolerances=TOLERANCE, binary_sha256="fixture"))
            salida(gate/"artifacts.json", pins())
            site = dict(step=13, rows=[2, 4], component=1)
            salida(gate/"sites.json", [dict(**site, comparison="P0", reference=0., candidate=1.)])
            result = dict(**site, reference_MPa=0., candidate_MPa=1.)
            for change in (dict(rows=[2, 3]), dict(component=2), dict(step=14),
                           dict(reference_MPa=1.e-15), dict(candidate_MPa=.9)):
                salida(root/"p0/sites.json", [{**result, **change}])
                with self.assertRaisesRegex(ValueError, "positions or values"):
                    reconcile(gate, root)


if __name__ == "__main__":
    unittest.main()
