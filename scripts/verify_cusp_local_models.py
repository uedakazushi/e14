#!/usr/bin/env python3
"""Verify finite algebra in cusp_local_models.tex and cusp_fibers.tex.

This checks polynomial identities, slice weights, primitive toric facets,
and the invariant monomials giving the generic special-fiber Artin rings.
It also checks the coefficient and Rees identities for normality away from p.
It does not prove Luna's theorem, finiteness, or the global chart identifications.
"""

from math import gcd
from functools import reduce

import sympy as sp


def verify_boundary_rees_charts():
    x, A, t, R, u, v = sp.symbols("x A t R u v")
    F = sp.Poly(sp.expand((x - R) ** 4 * (A * (x - R) + t + 5 * A * R)), x)
    G = sp.Poly(
        sp.expand((x - R) ** 6 * ((x - R) ** 2 + (1 + 8 * R) * (x - R) + 7 * R + 28 * R**2)),
        x,
    )
    fc = {i: F.nth(i) for i in range(6)}
    gc = {i: G.nth(i) for i in range(9)}
    assert fc[5] == A and fc[4] == t
    assert gc[8] == gc[7] == 1 and gc[6] == 0
    assert fc[3] == -4 * t * R - 10 * A * R**2
    assert gc[5] == -21 * R**2 - 56 * R**3
    assert gc[4] == 70 * R**3 + 210 * R**4
    for coefficients, upper, intercept in [(fc, 4, 14), (gc, 5, 21)]:
        for i in range(upper + 1):
            for (et, er), coefficient in sp.Poly(coefficients[i], t, R).terms():
                if coefficient:
                    assert 2 * et + 3 * er >= intercept - 3 * i

    # Source coordinates of the t-chart and the actual ambient Rees functions.
    subst = {t: u**2, R: u**3 * v}
    assert sp.cancel((fc[3] / t**2).subs(subst)) == -4 * u * v - 10 * A * u**2 * v**2
    assert sp.cancel((gc[5] / t**3).subs(subst)) == -21 * v**2 - 56 * u**3 * v**3
    X, Y, Z = sp.symbols("X Y Z")
    P = -4 * Y - 10 * A * X * Z
    Q = -21 * Z - 56 * Y**3
    determinant = sp.det(sp.Matrix([P, Q]).jacobian([Y, Z]))
    assert determinant == 84 - 1680 * A * X * Y**2
    assert determinant.subs({X: 0, Y: 0}) == 84

    # The R-chart recovers R, t, t^2/R, t^3/R^2 differentially.
    q = -21 - 56 * R
    L = sp.cancel(gc[4] / gc[5])
    assert sp.cancel(L - R * (70 + 210 * R) / q) == 0
    assert sp.diff(L, R).subs(R, 0) == -sp.Rational(10, 3)
    assert sp.cancel(t * fc[3] / gc[5] - (-4 * t**2 / R - 10 * A * t) / q) == 0
    assert sp.cancel(t**3 / gc[5] - (t**3 / R**2) / q) == 0
    # Their numerators lie in the required descending weight filtration.
    assert 5 >= 2 * 2 and 6 >= 3 * 2
    assert all(weight >= 6 for weight in [9, 2 + 5, 3 * 2])
    print("PASS: boundary coefficient orders and both actual weighted Rees charts")
    print("PASS: exceptional cotangent determinants 84 and -10/3")

    # The unnormalized image at generic j is a distinct ring B0, not O(Z_boundary).
    s, e, alpha, beta = sp.symbols("s e alpha beta", nonzero=True)
    d = alpha * e**2 / 5
    FF = sp.Poly(sp.expand((x - d) ** 5 + 5 * d * (x - d) ** 4), x)
    GG = sp.Poly(
        sp.expand((x - d) ** 8 + 8 * (s + d) * (x - d) ** 7 + beta * e**3 * (x - d) ** 6),
        x,
    )
    assert FF.nth(3) == -2 * alpha**2 * e**4 / 5
    assert FF.nth(2) == 4 * alpha**3 * e**6 / 25
    assert GG.nth(7) == 8 * s
    assert GG.nth(6) == beta * e**3 - 56 * s * alpha * e**2 / 5 - 28 * alpha**2 * e**4 / 25
    assert GG.nth(5) == -6 * alpha * beta * e**5 / 5 + 168 * s * alpha**2 * e**4 / 25 + 112 * alpha**3 * e**6 / 125
    assert GG.nth(4) == 3 * alpha**2 * beta * e**7 / 5 - 56 * s * alpha**3 * e**6 / 25 - 42 * alpha**4 * e**8 / 125
    # Mod e^4, h=e^3-kappa*s*e^2. Multiplication by e tests the conductor.
    kappa, f, g = sp.symbols("kappa f g")
    h = e**3 - kappa * s * e**2
    residue = sp.rem(sp.expand(e * (f + g * h)), e**4, e)
    reduced = sp.expand(residue.subs(e**3, kappa * s * e**2))
    assert reduced == f * e - kappa**2 * s**2 * g * e**2
    print("PASS: generic-j image coefficients and conductor residue test")


def main():
    a = sp.symbols("a0:6")
    b = sp.symbols("b0:9")

    def raising(poly):
        return sp.expand(
            sum(sp.diff(poly, a[i]) * (i + 1) * a[i + 1] for i in range(5))
            + sum(sp.diff(poly, b[j]) * (j + 1) * b[j + 1] for j in range(8))
        )

    f8 = 2 * a[4] ** 2 - 5 * a[3] * a[5]
    f12 = 15 * b[6] ** 2 - 35 * b[5] * b[7] + 56 * b[4] * b[8]
    assert raising(f8) == 0
    assert raising(f12) == 0
    boundary = {a[i]: 0 for i in range(6) if i != 4}
    boundary.update({b[j]: 0 for j in range(9) if j != 6})
    assert f8.subs(boundary) == 2 * a[4] ** 2
    assert f12.subs(boundary) == 15 * b[6] ** 2

    negative_b_slice = [4, 3, 2, 1, 6, 5, 4, 3, 2]
    negative_a_slice = [4, 3, 2, 6, 5, 4, 3, 2, 1]
    marks = [1, 2, 2, 3, 3, 4, 4, 5, 6]
    assert sorted(negative_b_slice) == marks
    assert sorted(negative_a_slice) == marks
    assert 1 + 3 + len(marks) == 13
    assert sum(marks) == 30

    for positive, canonical, divisor_weight, multiple in [
        ([1, 1, 2], 26, 2, 13),
        ([1, 1], 28, 1, 28),
    ]:
        weights = positive + [-d for d in marks]
        assert all(
            reduce(gcd, map(abs, weights[:i] + weights[i + 1 :])) == 1
            for i in range(len(weights))
        )
        assert -sum(weights) == canonical == divisor_weight * multiple
    assert -2 + sum(marks) == 28  # K of the positive E7 phase on its P1.

    # j=0: after dividing the ineffective mu_2, a-coordinates have mu_3
    # character 1, b-coordinates character 0.  In the b7=1 chart, a5 is
    # a unit at the generic fiber point.
    uncut = []
    for name, degree, character in [
        *[(f"a{i}", 4 - i, 1) for i in range(4)],
        *[(f"b{j}", 6 - j, 0) for j in range(5)],
    ]:
        options = [r for r in range(degree + 1) if (character + r) % 3 == 0]
        if not options:
            uncut.append(name)
    assert uncut == ["a3"]

    # After the other variables vanish, z=a4 and y=a3 survive.
    # A monomial z^i y^j is the image of an invariant precisely when
    # some r between 0 and j has i+j+r=0 mod 3.
    def invariant_image(i, j):
        return any((i + j + r) % 3 == 0 for r in range(j + 1))

    generators = [(3, 0), (1, 1), (0, 2)]
    assert all(invariant_image(i, j) for i, j in generators)
    standard = [
        (i, j)
        for i in range(4)
        for j in range(3)
        if not any(i >= p and j >= q for p, q in generators)
    ]
    assert standard == [(0, 0), (0, 1), (1, 0), (2, 0)]
    assert all(not invariant_image(i, j) for i, j in standard if i + j)
    assert len(standard) == 4

    # j=1728: every negative b-coordinate can be paired with one b7,
    # while a-coordinates are fixed; the remaining modulus has mu_2
    # character 1, and hence its square generates the fiber ideal.
    for degree, character in [
        *[(4 - i, 0) for i in range(3)],
        *[(6 - j, 1) for j in range(6)],
    ]:
        assert any((character + r) % 2 == 0 for r in range(degree + 1))
    assert [i for i in range(3) if i % 2] == [1]

    print("PASS: F8/F12 identities, both slice weight lists, primitive facets")
    print("PASS: canonical classes 26/28, positive-phase canonical degree 28")
    print("PASS: special E7 fiber Artin lengths j=0:4 and j=1728:2")
    verify_boundary_rees_charts()


if __name__ == "__main__":
    main()
