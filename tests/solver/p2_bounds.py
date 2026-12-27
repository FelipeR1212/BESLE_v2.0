"""Exact bounds on the *area mean* in the continuum P2 problem. SymPy only.

Run from the repository root: python tests/solver/p2_bounds.py > bounds.json
No finite element, BESLE or historical output is used to compute the bounds.

Use the unit cube [0,1] x [-1/2,1/2]^2, E=1, nu=3/10, unit axial
traction at x=1, zero displacement at x=0, all other faces free.
With w the exact displacement, F(v)=integral_{x=1} v_x dA, and
a(v,v)=integral eps(v):C:eps(v) dV, equilibrium gives F(v)=a(w,v).
The desired mean is J=F(w)=a(w,w). For any trial displacement v
vanishing on the clamp, J-[2F(v)-a(v,v)]=a(w-v,w-v)>=0.
For any symmetric equilibrated stress T with the required tractions,
integration by parts gives integral T:eps(w) dV=J. Hence
integral T:S:T dV-J=integral (T-sigma):S:(T-sigma) dV >= 0,
where S=C^-1 and sigma=C:eps(w). The clamp reaction is unspecified.
Trial fields need not be exact solutions or have matching local values.
Reference: Anand and Govindjee (2020), doi:10.1093/oso/9780198864721.003.0012.
"""
from argparse import ArgumentParser
from functools import lru_cache
import json
from pathlib import Path

import sympy as sp

x, y, z = xyz = sp.symbols("x y z")
nu = sp.Rational(3, 10)
mu = 1/(2*(1+nu))
lam = nu/((1+nu)*(1-2*nu))
UNIT = sp.diag(1, 0, 0)
# L=10 mm, p=100 MPa, E=200000 MPa. Unit compliance converts to pL/E.
SCALE_UM = sp.Rational(100*10000, 200000)
GUIDE = sp.Rational(4926, 1000)
TOL = sp.Rational(1, 200)


def require(value, message):
    if not value:
        raise ValueError(message)


def strain(v):
    g = v.jacobian(xyz)
    return (g+g.T)/2


def stiffness(e):
    return 2*mu*e + lam*e.trace()*sp.eye(3)


def compliance(t):
    return (1+nu)*t - nu*t.trace()*sp.eye(3)


@lru_cache(None)
def moment(i, j, k):
    if j % 2 or k % 2:
        return sp.S.Zero
    return sp.Rational(1, (i+1)*(j+1)*(k+1)*2**(j+k))


def integral(p):
    return sum(c*moment(*e) for e, c in p.terms())


def polynomials(field):
    return [sp.Poly(v, *xyz, domain=sp.QQ) for v in field]


def product(a, b):
    # All nine tensor entries, including each off-diagonal pair twice.
    require(len(a) == len(b) == 9, "tensor dimensions")
    return sum(integral(u*v) for u, v in zip(a, b) if not u.is_zero and not v.is_zero)


def load(v):
    return integral(sp.Poly(v[0].subs(x, 1), *xyz, domain=sp.QQ))


def airy(f, i, j):
    """Planar equilibrium holds at every value of the third coordinate."""
    t = sp.zeros(3)
    t[i, i] = f.diff(xyz[j], 2)
    t[j, j] = f.diff(xyz[i], 2)
    t[i, j] = t[j, i] = -f.diff(xyz[i], xyz[j])
    return t


def fields(nx, nt):
    vy, vz = (1-4*y**2)**2, (1-4*z**2)**2
    v, t = [], []
    for i in range(nx):
        a = x**(i+1)
        b = (1-x)**(i+2)
        for j in range(nt):
            p, q = y**(2*j), z**(2*j)
            v.extend((sp.Matrix([a*(p+q), 0, 0]), sp.Matrix([0, a*y*p, a*z*q])))
            t.append(airy(b*vy*p, 0, 1) + airy(b*vz*q, 0, 2))
        v.extend((sp.Matrix([a*y**2*z**2, 0, 0]), sp.Matrix([0, a*y*z**2, a*z*y**2])))
        t.append(airy((1-x)**i*vy*vz, 1, 2))
        t.append(airy(b*vy*z**2, 0, 1) + airy(b*vz*y**2, 0, 2))
    return v, t


def fit(basis, tensors, operator, rhs):
    a = [polynomials(t) for t in tensors]
    b = [polynomials(operator(t)) for t in tensors]
    k = sp.zeros(len(basis))
    for i in range(len(basis)):
        for j in range(i+1):
            k[i, j] = k[j, i] = product(a[i], b[j])
    f = sp.Matrix(rhs)
    coeff = k.inv(method="DM")*f
    require(k*coeff == f, "trial coefficients")
    trial = sum((c*v for c, v in zip(coeff, basis)), sp.zeros(*basis[0].shape))
    return [str(c) for c in coeff], trial.applyfunc(sp.expand)


def check_fields(v, t):
    def zero(expr):
        return all(sp.expand(a) == 0 for a in expr)
    require(zero(v.subs(x, 0)), "clamp displacement")
    require(zero(t-t.T), "stress symmetry")
    div = [sum(t[i, j].diff(xyz[j]) for j in range(3)) for i in range(3)]
    require(zero(div), "volume equilibrium")
    require(zero((t-UNIT)[:, 0].subs(x, 1)), "loaded traction")
    for j in (1, 2):
        for side in (-sp.S.Half, sp.S.Half):
            require(zero(t[:, j].subs(xyz[j], side)), "side traction")


def verify(v, t):
    """Re-evaluate the two functionals directly on the complete trial fields."""
    check_fields(v, t)
    e = strain(v)
    require(all(sp.expand(q) == 0 for q in compliance(stiffness(e))-e), "material inverse")
    work = load(v)
    require(product(polynomials(t), polynomials(e)) == work, "virtual work")
    lower = 2*work - product(polynomials(e), polynomials(stiffness(e)))
    upper = product(polynomials(t), polynomials(compliance(t)))
    require(0 < lower <= upper <= 1, "bounds outside uniaxial upper limit")
    return lower*SCALE_UM, upper*SCALE_UM


def results(lo, hi):
    return dict(scale_um=str(SCALE_UM), lower_um=str(lo), upper_um=str(hi),
                lower_decimal=str(lo.evalf(18)), upper_decimal=str(hi.evalf(18)),
                guide_um=str(GUIDE), relative_tolerance=str(TOL),
                guide_min_um=str(GUIDE*(1-TOL)), guide_max_um=str(GUIDE*(1+TOL)),
                below_guide_band=bool(hi < GUIDE*(1-TOL)),
                minimum_relative_gap=float(1-hi/GUIDE))


def bounds(nx=6, nt=4):
    v, t = fields(nx, nt)
    cv, trial_v = fit(v, list(map(strain, v)), stiffness, list(map(load, v)))
    base = polynomials(compliance(UNIT))
    ct, delta = fit(t, t, compliance, [-product(polynomials(r), base) for r in t])
    lower, upper = verify(trial_v, UNIT+delta)
    return dict(sympy=sp.__version__, scope="area average on undeformed loaded face, linear isotropic P2",
                nx=nx, nt=nt, displacement_coeffs=cv, stress_coeffs=ct,
                source="https://doi.org/10.1093/oso/9780198864721.003.0012", **results(lower, upper))


def check_certificate(data):
    """Verify the saved witness fields without fitting any coefficients."""
    nx, nt = data["nx"], data["nt"]
    require(type(nx) is int and type(nt) is int and 1 <= nx <= 6 and 1 <= nt <= 4, "basis size")
    v, t = fields(nx, nt)

    def assemble(base, terms, key):
        values = data[key]
        require(len(terms) == len(values), key)
        for part, value in zip(terms, values):
            p, sep, q = value.partition("/")
            base = base + sp.Rational(int(p), int(q) if sep else 1)*part
        return base.applyfunc(sp.expand)

    trial = assemble(sp.zeros(3, 1), v, "displacement_coeffs")
    stress = assemble(UNIT, t, "stress_coeffs")
    lo, hi = verify(trial, stress)
    require(all(data[k] == v for k, v in results(lo, hi).items()), "certificate endpoints or reference")
    return lo, hi


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--verify", type=Path)
    saved = parser.parse_args().verify
    if saved:
        lo, hi = check_certificate(json.loads(saved.read_bytes()))
        print("Verified P2 area mean bounds in micrometres", lo.evalf(18), hi.evalf(18))
    else:
        print(json.dumps(bounds(), indent=2, allow_nan=False))
