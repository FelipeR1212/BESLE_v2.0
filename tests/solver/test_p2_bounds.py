"""Small rational checks. The full P2 certificate is generated separately."""
from importlib.util import find_spec
import unittest


@unittest.skipUnless(find_spec("sympy"), "optional P2 certificate requires SymPy")
class TestBounds(unittest.TestCase):
    def test_tensor_integrals(self):
        import p2_bounds as p
        self.assertEqual(p.moment(1, 2, 0), p.sp.Rational(1, 24))
        self.assertEqual(p.moment(0, 0, 1), 0)
        self.assertEqual(p.product(p.polynomials(p.UNIT), p.polynomials(p.compliance(p.UNIT))), 1)
        shear = p.sp.Matrix([[0, 1, 0], [1, 0, 0], [0, 0, 0]])
        self.assertEqual(p.product(p.polynomials(shear), p.polynomials(shear)), 2)

    def test_admissibility(self):
        import p2_bounds as p
        v = p.sp.Matrix([p.x, 0, 0])
        p.check_fields(v, p.UNIT)
        with self.assertRaisesRegex(ValueError, "clamp"):
            p.check_fields(v + p.sp.ones(3, 1), p.UNIT)
        for bad, reason in [(p.x*p.UNIT, "equilibrium"), (2*p.UNIT, "loaded traction"),
                            (p.sp.eye(3), "side traction"),
                            (p.sp.Matrix([[0, 1, 0], [0, 0, 0], [0, 0, 0]]), "symmetry")]:
            with self.subTest(reason=reason), self.assertRaisesRegex(ValueError, reason):
                p.check_fields(v, bad)

    def test_certificate(self):
        import p2_bounds as p
        data = p.bounds(3, 1)
        lo, hi = p.check_certificate(data)
        self.assertLess(lo, hi)
        self.assertLess(hi, p.GUIDE*(1-p.TOL))
        for key in ("lower_um", "upper_um", "relative_tolerance"):
            with self.subTest(key=key), self.assertRaisesRegex(ValueError, "endpoints"):
                p.check_certificate({**data, key: "0"})


if __name__ == "__main__":
    unittest.main()
