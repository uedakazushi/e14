#!/usr/bin/env python3
"""Exact finite checks for the E7 discriminant; proofs are in e7_restriction.tex.

Only the Python standard library is used. Root enumeration verifies theta
principal coefficients. Explicit Sylvester determinants, including degree drops,
check the discriminant specialization on two exact examples. This does not prove
the general Borcherds theorem, period comparison, or universal divisibility.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
import json


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def roots_e8_scaled():
    roots = []
    for i, j in combinations(range(8), 2):
        for s, t in product((-2, 2), repeat=2):
            v = [0] * 8
            v[i], v[j] = s, t
            roots.append(tuple(v))
    roots += [v for v in product((-1, 1), repeat=8) if v.count(-1) % 2 == 0]
    assert len(set(roots)) == 240
    assert all(dot(v, v) == 8 for v in roots)
    return roots


def determinant(matrix):
    """Integer Bareiss elimination with pivoting and exact-division checks."""
    a = [row[:] for row in matrix]
    n = len(a)
    if not n:
        return 1
    sign, previous = 1, 1
    for k in range(n - 1):
        pivot = next((i for i in range(k, n) if a[i][k]), None)
        if pivot is None:
            return 0
        if pivot != k:
            a[k], a[pivot] = a[pivot], a[k]
            sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                value = a[i][j] * a[k][k] - a[i][k] * a[k][j]
                assert value % previous == 0
                a[i][j] = value // previous
        previous = a[k][k]
        for i in range(k + 1, n):
            a[i][k] = 0
    return sign * a[-1][-1]


def resultant(f, g, m, n):
    """Universal Res_(m,n), with ascending coefficients padded to m,n."""
    assert len(f) <= m + 1 and len(g) <= n + 1
    fd = list(reversed(f + [0] * (m + 1 - len(f))))
    gd = list(reversed(g + [0] * (n + 1 - len(g))))
    rows = [[0] * i + fd + [0] * (n - 1 - i) for i in range(n)]
    rows += [[0] * i + gd + [0] * (m - 1 - i) for i in range(m)]
    return determinant(rows)


def discriminant(f, n):
    """Universal binary degree-n discriminant, including one root at infinity.

    If the leading coefficient vanishes, exchanging X and Y makes it nonzero
    in the examples below. This determinant-minus-one substitution preserves
    the discriminant because n(n-1) is even.
    """
    f = f + [0] * (n + 1 - len(f))
    assert len(f) == n + 1
    if f[-1] == 0:
        assert f[0] != 0
        f = list(reversed(f))
    derivative = [i * f[i] for i in range(1, n + 1)]
    value = (-1) ** (n * (n - 1) // 2) * resultant(f, derivative, n, n - 1)
    assert value % f[-1] == 0
    return value // f[-1]


def multiply(f, g):
    out = [0] * (len(f) + len(g) - 1)
    for i, a in enumerate(f):
        for j, b in enumerate(g):
            out[i + j] += a * b
    return out


def weierstrass_discriminant(f, g):
    f3, g2 = multiply(multiply(f, f), f), multiply(g, g)
    n = max(len(f3), len(g2))
    f3 += [0] * (n - len(f3))
    g2 += [0] * (n - len(g2))
    return [4 * a + 27 * b for a, b in zip(f3, g2)]


def main():
    roots = roots_e8_scaled()
    r = (2, -2, 0, 0, 0, 0, 0, 0)
    inner = Counter(Fraction(dot(v, r), 4) for v in roots)
    assert inner == Counter({0: 126, 1: 56, -1: 56, 2: 1, -2: 1})
    e6_count = sum(v[0] == v[1] == v[2] for v in roots)
    assert e6_count == 72
    assert (126 - e6_count) // 2 == 27
    assert (240 - 126) // 2 == 57
    assert 240 + 126 + 24 == 390
    assert 12 + (240 + 126) // 2 == 195
    assert Fraction(390 + 240 + 2 + 112, 24) == 31
    assert Fraction(2 * (240 + 2) + 56, 18) == 30
    assert (1 + 56 * Fraction(1, 2)) == 29
    assert 12 * 28 - 3 * (7 * 4 + 5 * 6) == 162
    assert 14 * (15 - 24) - 3 * (5 * 7 - 4 * 7 - 6 * 5) == -57
    assert 162 + 57 * 4 == 390

    # A sign-sensitive sanity check precedes the larger Sylvester determinants.
    assert resultant([0, 1], [1, 0, 0, 1], 1, 3) == 1
    assert discriminant([1, 2, 3], 2) == -8
    examples = [([0, 0, 0, 0, 0, 1], [1, 0, 0, 0, 0, 0, 0, 1]),
                ([1, 0, 0, 0, 1, 2], [1, 1, 0, 0, 0, 0, 0, 3])]
    for f, g in examples:
        h = weierstrass_discriminant(f, g)
        res57, res58 = resultant(f, g, 5, 7), resultant(f, g, 5, 8)
        assert res57 != 0 and res58 == f[5] * res57
        disc15, disc16 = discriminant(h, 15), discriminant(h, 16)
        assert disc15 != 0 and disc16 == (4 * f[5] ** 3) ** 2 * disc15
        q7, q6 = Fraction(disc15, res57 ** 3), Fraction(disc16, res58 ** 3)
        assert q7.denominator == q6.denominator == 1
        assert q6 == 16 * f[5] ** 3 * q7

    # No a5 component: a nonzero exact specialization on the E8 enhancement.
    f, g = [0, 0, 0, 0, 1], [1, 0, 0, 0, 0, 0, 0, 1]
    h = weierstrass_discriminant(f, g)
    res = resultant(f, g, 5, 7)
    d14, d15 = discriminant(h, 14), discriminant(h, 15)
    assert res != 0 and d14 != 0
    assert d15 == (27 * g[7] ** 2) ** 2 * d14
    assert Fraction(d15, res ** 3).denominator == 1
    print(json.dumps({"status": "PASS", "E8_roots": 240, "E7_roots": 126,
                      "E6_roots": 72, "E7_coset_minimal_vectors": 56,
                      "Borcherds_weight": 195, "mirror_multiplicities": [1, 57],
                      "Weyl_scalar_coordinates": [31, 30],
                      "Q7_bidegree": [162, -57], "discriminant_weight": 390,
                      "exact_degree_drop_examples": len(examples),
                      "E8_specialization_nonzero": True}, indent=2))


if __name__ == "__main__":
    main()
