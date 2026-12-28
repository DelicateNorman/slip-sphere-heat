"""Independent quadrature, symbolic checks and negative controls."""

import json
from copy import deepcopy
from fractions import Fraction as Q
import numpy as np
from scipy.special import eval_jacobi, roots_legendre
import sympy as s
import mpmath as mp
from check import verify, limit, ball, ctx


def audit(record):
    # u_theta/sin(theta) via Jacobi polynomials; differentiate radial modes numerically.
    x, w = roots_legendre(180)
    x = (x + 1) / 2
    w = w / 2

    def tangential(r):
        out = 0
        for i, y in enumerate(record["weights"]):
            n = 2 * i + 2
            pn = 0.5 * (n + 1) * eval_jacobi(n - 1, 1, 1, x)
            out = out + float(Q(y)) * pn * (n * r ** (-n - 2) - (n - 2) * r ** (-n)) / (
                n * (n + 1)
            )
        return out

    f = tangential(1.0)
    derivative = tangential(1.0 + 1e-17j).imag / 1e-17
    traction = f - derivative
    # Integrate over both hemispheres and divide by 16 pi.
    power = w @ ((1 - x * x) * f * traction) / 4
    A = w @ ((1 - x * x) * f)
    coeff = 2 * np.sqrt(A / (np.sqrt(power) * np.pi))
    ref = verify(record)
    assert abs(ref - float(coeff)) < 1e-11
    print("traction quadrature", format(power, ".13g"), "flux", format(coeff, ".13g"))


def symbols():
    r = s.symbols("r", positive=True)
    n, j = s.symbols("n j", integer=True, positive=True)
    k = n * (n + 1)
    f = r ** (2 - n) - r ** (-n)

    def L(g):
        return s.diff(g, r, 2) - k * g / r**2

    assert s.simplify(L(L(f))) == 0
    g = r / (r - 1)
    assert s.simplify(-s.diff(g, r) - 2 * g / r - 1 / (r - 1) ** 2 + 2 / (r - 1)) == 0
    # Compare consecutive terms with the hypergeometric form.
    a = (2 * j + 1) / (2 * j * (j + 1) ** 2)
    ratio = a.subs(j, j + 1) / a * ((2 * j - 1) / (2 * j)) ** 2
    t = j - 1
    alt = (
        (t + s.Rational(5, 2))
        * (t + 2)
        * (t + s.Rational(1, 2)) ** 2
        / ((t + s.Rational(3, 2)) * (t + 3) ** 2 * (t + 1))
    )
    assert s.simplify(ratio - alt) == 0
    print("stream equation, radial barrier and series ratio exact")


def main():
    ctx.prec = 168
    symbols()
    with open("profiles.json") as f:
        records = json.load(f)
    for item in records:
        audit(item)
    mp.mp.dps = 42
    k2 = mp.mpf(3) / 8 * mp.hyper([2.5, 2, 0.5, 0.5], [1.5, 3, 3], 1)
    coeff = 2 * k2 ** mp.mpf(".25") / mp.sqrt(mp.pi)
    print("alternative", mp.nstr(coeff, 25))
    assert limit(150000).contains(ball(Q(str(coeff))))
    for w, d in [
        (["1", "-3"], "0.1"),
        (["0", "1"], "0.1"),
        (["1"], "0.884"),
        (["1", "-5/9"], "0.903"),
    ]:
        false = deepcopy(records[0])
        false.update(weights=w, above=d)
        try:
            verify(false)
        except ValueError as err:
            print("rejected", err)
        else:
            raise AssertionError("bad claim passed")


if __name__ == "__main__":
    main()
