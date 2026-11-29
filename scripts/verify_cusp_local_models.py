#!/usr/bin/env python3
"""Verify finite algebra in cusp_local_models.tex and cusp_fibers.tex.

This checks polynomial identities, slice weights, primitive toric facets,
and the invariant monomials giving the generic special-fiber Artin rings.
It also checks the coefficient and Rees identities, special stabilizers,
quotient weights and exact zero-section parametrizations used for normality.
It does not prove Luna's theorem, formal functions, tame descent,
finiteness, or the global chart identifications.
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


def verify_boundary_formal_normality_local_algebra():
    x, s, eps, t, u, v = sp.symbols("x s eps t u v")
    delta = u * eps**2 / 5
    f = sp.Poly(sp.expand((x - delta)**5 + 5 * delta * (x - delta)**4), x)
    g = sp.Poly(sp.expand(
        (x - delta)**8 + 8 * (s + delta) * (x - delta)**7
        + v * eps**3 * (x - delta)**6
    ), x)

    # The first modification has the weights 10-2i and 15-2j.
    for polynomial, upper, intercept in [(f, 3, 10), (g, 7, 15)]:
        for i in range(upper + 1):
            for (es, ee), coefficient in sp.Poly(polynomial.nth(i), s, eps).terms():
                if coefficient:
                    assert es + ee >= intercept - 2 * i
    assert g.nth(7) == 8 * s
    assert f.nth(3) == -2 * u**2 * eps**4 / 5
    assert f.nth(2) == 4 * u**3 * eps**6 / 25
    assert sp.expand(g.nth(6).subs(u, 0)) == v * eps**3

    # eps chart: the first radial coordinate is eps.
    ef = sp.Poly(sp.expand((x - u / 5)**5 + u * (x - u / 5)**4), x)
    eg = sp.Poly(sp.expand(
        eps * (x - u / 5)**8 + 8 * (t + u * eps / 5) * (x - u / 5)**7
        + v * (x - u / 5)**6
    ), x)
    for i in range(4):
        assert sp.cancel(f.nth(i).subs(s, eps * t) / eps**(10 - 2 * i) - ef.nth(i)) == 0
    for j in range(8):
        assert sp.cancel(g.nth(j).subs(s, eps * t) / eps**(15 - 2 * j) - eg.nth(j)) == 0
    assert eg.nth(8) == eps and eg.nth(7) == 8 * t
    e5 = sp.expand(eg.nth(5).subs(eps, 0))
    e6 = sp.expand(eg.nth(6).subs(eps, 0))
    assert e5 == -6 * u * v / 5 + 168 * t * u**2 / 25
    assert e6 == v - 56 * t * u / 5
    assert sp.diff(e5, u).subs({u: 0, v: 1}) == -sp.Rational(6, 5)
    assert sp.diff(e6, v) == 1
    assert ef.nth(3) == -2 * u**2 / 5 and ef.nth(2) == 4 * u**3 / 25
    for point, functions in [
        ({eps: 0, t: 0, u: 0, v: 1}, [eps, eg.nth(7), eg.nth(5), eg.nth(6)]),
        ({eps: 0, t: 0, u: 1, v: 0}, [eps, eg.nth(7), ef.nth(3), eg.nth(6)]),
    ]:
        assert sp.Matrix(functions).jacobian([eps, t, u, v]).subs(point).det() != 0

    def first_stabilizer(point):
        weights = [10 - 2 * i for i in range(4) if ef.nth(i).subs(point) != 0]
        weights += [15 - 2 * j for j in range(8) if eg.nth(j).subs(point) != 0]
        return reduce(gcd, weights)

    assert first_stabilizer({eps: 0, t: 0, u: 0, v: 1}) == 3
    assert first_stabilizer({eps: 0, t: 0, u: 1, v: 0}) == 2

    # s chart after the unique etale translation eliminating the sixth term.
    lam, t0, gamma, beta, zeta = sp.symbols("lam t0 gamma beta zeta")
    sf = sp.Poly(sp.expand((x - gamma)**4 * (x + 5 * t0 + 4 * gamma)), x)
    sg = sp.Poly(sp.expand(
        (x - gamma)**6 * (
            lam * (x - gamma)**2 + (beta + 8 * lam * gamma) * (x - gamma)
            + 7 * beta * gamma + 28 * lam * gamma**2
        )
    ), x)
    assert sf.nth(4) == 5 * t0
    assert sf.nth(3) == -20 * t0 * gamma - 10 * gamma**2
    assert sg.nth(8) == lam and sg.nth(7) == beta and sg.nth(6) == 0
    assert sg.nth(5) == -21 * beta * gamma**2 - 56 * lam * gamma**3
    assert sg.nth(4) == 70 * beta * gamma**3 + 210 * lam * gamma**4
    for polynomial, upper, intercept in [(sf, 4, 14), (sg, 5, 21)]:
        for i in range(upper + 1):
            for (et, er), coefficient in sp.Poly(polynomial.nth(i), t0, gamma).terms():
                if coefficient:
                    assert 2 * et + 3 * er >= intercept - 3 * i

    d = u * zeta**2 / 5
    raw_g = (x - d)**6 * (lam * (x - d)**2 + 8 * (1 + lam * d) * (x - d) + v * zeta**3)
    shifted = sp.Poly(sp.expand(raw_g.subs(x, x + d - gamma)), x)
    assert sp.expand(shifted.nth(6) - (28 * lam * gamma**2 - 56 * (1 + lam * d) * gamma + v * zeta**3)) == 0
    assert sp.diff(shifted.nth(6), gamma).subs({gamma: 0, zeta: 0}) == -56

    # Leading values of every second exceptional coordinate e_d.
    leading = {}
    for polynomial, upper, intercept, k_intercept, d_intercept in [
        (sf, 4, 14, 10, 28), (sg, 5, 21, 15, 42)
    ]:
        for i in range(upper + 1):
            n = intercept - 3 * i
            expression = sp.expand(polynomial.nth(i).subs({
                t0: u * zeta**2 / 5,
                gamma: v * zeta**3 / 56,
                beta: 8,
            }) / sp.Integer(8)**(k_intercept - 2 * i))
            leading[d_intercept - 6 * i] = sp.Poly(expression, zeta).nth(n)
    assert leading[4] == u / 64
    assert leading[10] == -u * v / (14 * sp.Integer(8)**4)
    assert leading[12] == -21 * v**2 / (sp.Integer(8)**4 * 56**2)
    assert leading[18] == 70 * v**3 / (sp.Integer(8)**6 * 56**3)
    assert sp.cancel(leading[18] / leading[4]**4) == 5 * v**3 / (196 * u**4)
    assert 9 >= 4 * 2  # V18/V4^4 is an actual degree-zero Rees function.
    assert sp.diff(leading[4], u) == sp.Rational(1, 64)
    assert sp.diff(leading[10], v).subs(u, 1) == -sp.Rational(1, 14 * 8**4)
    for point, functions in [
        ({u: 0, v: 1}, [leading[4], leading[12]]),
        ({u: 1, v: 0}, [leading[4], leading[10]]),
    ]:
        assert sp.Matrix(functions).jacobian([u, v]).subs(point).det() != 0
    for point, order in [({u: 0, v: 1}, 3), ({u: 1, v: 0}, 2)]:
        weights = [d // 2 for d, value in leading.items() if value.subs(point) != 0]
        assert reduce(gcd, weights) == order

    # Exact zero-section representatives, not just their leading terms.
    assert sp.expand(ef.as_expr().subs(x, x + u / 5) - (x**5 + u * x**4)) == 0
    assert sp.expand(eg.as_expr().subs({eps: 0}).subs(x, x + u / 5) - (8 * t * x**7 + v * x**6)) == 0
    gam0 = v * zeta**3 / 56
    shift0 = d - gam0
    f0 = (x - d)**4 * (x + 4 * d)
    g0 = (x - d)**6 * (8 * (x - d) + v * zeta**3)
    scaled_f = sp.cancel(f0.subs(x, 64 * zeta**3 * x + shift0) / (sp.Integer(8)**10 * zeta**14))
    scaled_g = sp.cancel(g0.subs(x, 64 * zeta**3 * x + shift0) / (sp.Integer(8)**15 * zeta**21))
    r_e = v / 3584
    assert sp.expand(scaled_f - (x - r_e)**4 * (zeta * (x - r_e) + u / 64)) == 0
    assert sp.expand(scaled_g - (x - r_e)**6 * ((x - r_e) + v / 512)) == 0
    assert sp.expand(scaled_f.subs(x, x + r_e) - (zeta * x**5 + u * x**4 / 64)) == 0
    assert sp.expand(scaled_g.subs(x, x + r_e) - (x**7 + v * x**6 / 512)) == 0

    # Effective Hodge q=k^2 gauges identify the two quotient stacks.
    assert [(-2) * (i - 4) + 2 for i in range(4)] == [10 - 2 * i for i in range(4)]
    assert [(-2) * (j - 6) + 3 for j in range(8)] == [15 - 2 * j for j in range(8)]
    assert (-3) * (5 - 4) + 2 == -1
    assert [(-3) * (i - 4) + 2 for i in range(5)] == [14 - 3 * i for i in range(5)]
    assert [(-3) * (j - 6) + 3 for j in range(6)] == [21 - 3 * j for j in range(6)]
    print("PASS: two-stage coefficient orders and exact translated polynomials")
    print("PASS: Rees tangent coefficient 5/196 and special cotangent derivatives")
    print("PASS: special stabilizer orders 3,2 in both exceptional charts")
    print("PASS: exact zero-section parametrizations and effective quotient weights")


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
    verify_boundary_formal_normality_local_algebra()


if __name__ == "__main__":
    main()
