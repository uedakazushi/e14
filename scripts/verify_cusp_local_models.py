#!/usr/bin/env python3
"""Verify finite algebra used in papers/sections/cusp_local_models.tex.

This checks polynomial identities, slice weights, primitive toric facets,
and the invariant monomials giving the generic special-fiber Artin rings.
It does not prove Luna's theorem or the identification of the global charts.
"""

from math import gcd
from functools import reduce

import sympy as sp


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


if __name__ == "__main__":
    main()
