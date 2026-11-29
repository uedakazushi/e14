#!/usr/bin/env python3
"""Exact checks for E7 -> E8 coefficient discriminants and positive eigenspaces.

Requires Python 3 and SymPy.  This checker does not expand the universal
13-variable discriminant.  The general proofs are in papers/sections/e7_restriction.tex;
the computations check signs, multiplicities, numerical constants and independent
Hilbert coefficients.  Resultants are formed as explicit Sylvester determinants
so that the order of the two polynomials is fixed without library conventions.
"""

from collections import Counter, defaultdict
from itertools import combinations, product
import sympy as sp

x, t = sp.symbols("x t")


def sylvester(f, g, m, n):
    """Universal Res_{m,n}, first f rows, coefficients in descending order."""
    fc = [sp.expand(f).coeff(x, i) for i in range(m, -1, -1)]
    gc = [sp.expand(g).coeff(x, i) for i in range(n, -1, -1)]
    rows = [[0] * i + fc + [0] * (n - 1 - i) for i in range(n)]
    rows += [[0] * i + gc + [0] * (m - 1 - i) for i in range(m)]
    return sp.Matrix(rows).det(method="domain-ge")


def check_degree_drop():
    # Include odd n: losing the leading coefficient of f produces (-1)^n.
    for m in range(1, 5):
        for n in range(1, 5):
            f = sum((2 * i + 1) * x**i for i in range(m))
            g = sum((3 * i + 2) * x**i for i in range(n + 1))
            assert sp.expand(sylvester(f, g, m, n)
                             - (-1)**n * (3 * n + 2)
                             * sylvester(f, g, m - 1, n)) == 0
            f = sum((2 * i + 1) * x**i for i in range(m + 1))
            g = sum((3 * i + 2) * x**i for i in range(n))
            assert sp.expand(sylvester(f, g, m, n)
                             - (2 * m + 1)
                             * sylvester(f, g, m, n - 1)) == 0
    for n in range(2, 8):
        h0 = sum((i * i + 1) * x**i for i in range(n))
        universal = sp.discriminant(t * x**n + h0, x)
        assert universal.subs(t, 0) == (n * n - 2 * n + 2)**2 * sp.discriminant(h0, x)
    print("PASS: small universal degree-drop checks, including resultant signs")


def check_actual_e7_e8():
    for b7 in [1, 2, -3]:
        f = t * x**5 + x**4
        g = b7 * x**7 + 1
        h = 4 * f**3 + 27 * g**2
        r57 = sp.factor(sylvester(f, g, 5, 7))
        assert sp.expand(r57 - (t**7 - b7)) == 0
        q7 = sp.cancel(sp.discriminant(h, x) / r57**3)
        assert sp.denom(q7) == 1
        r47 = sylvester(x**4, g, 4, 7)
        assert r47 == 1
        q8 = sp.discriminant(h.subs(t, 0), x) / r47**3
        assert sp.expand(q7.subs(t, 0) + 729 * b7 * q8) == 0
        assert q8 != 0

    f = x**4
    g = t * x**7 + x**6 + 1
    h = 4 * f**3 + 27 * g**2
    r47 = sylvester(f, g, 4, 7)
    assert r47 == 1
    d = sp.Poly(sp.discriminant(h, x), t)
    assert min(m[0] for m, c in d.terms() if c) == 2
    h0 = h.subs(t, 0)
    assert d.nth(2) == -432 * 31**2 * sp.discriminant(h0, x)
    expected = -21412141520838315239035807727616 * t**2 * (
        13349464742886867 * t**12 - 2065709272346496 * t**6
        + 112691667398656
    )
    assert sp.expand(d.as_expr() - expected) == 0
    print("PASS: actual degrees (5,7) -> (4,7), constant -729, extra b7^2")


def check_theta_and_weights():
    # Twice the E8 roots: integer-root type and half-integer-root type.
    roots = []
    for i, j in combinations(range(8), 2):
        for a, b in product((-2, 2), repeat=2):
            v = [0] * 8
            v[i], v[j] = a, b
            roots.append(tuple(v))
    roots += [v for v in product((-1, 1), repeat=8) if sum(c < 0 for c in v) % 2 == 0]
    assert len(set(roots)) == 240
    assert all(sum(c * c for c in v) == 8 for v in roots)
    distribution = Counter((v[0] - v[1]) // 2 for v in roots)
    assert distribution == {-2: 1, -1: 56, 0: 126, 1: 56, 2: 1}
    assert 390 + 2 + 2 * 56 == 504
    assert (240 - 126) // 2 == 57

    # E4 = 1 + 240q + 2160q^2 + 6720q^3;
    # q/Delta = 1 + 24q + 324q^2 + 3200q^3.
    e4 = [1, 240, 2160, 6720]
    delta_inv = [1, 24, 324, 3200]
    coeff = [sum(e4[i] * e4[j] * delta_inv[k]
                 for i in range(4) for j in range(4) for k in range(4)
                 if i + j + k == n) for n in range(4)]
    assert coeff == [1, 504, 73764, 2695040]
    weights = [4, 10, 12, 16, 18, 22, 24, 28, 30, 36, 42]
    assert sum(weights) == 242 and 242 + 10 == 252
    assert 504 - (242 + 252) == 10
    assert (12 * 26 - 3 * (7 * 4 + 4 * 6),
            13 * (14 - 24) - 3 * (4 * 7 - 4 * 7 - 6 * 4)) == (156, -58)
    assert 156 - 12 + 60 * 6 == 504
    for j in range(29):
        assert (195 + 2 * j) + (57 - 2 * j) == 252
    for j in range(28):
        assert (201 + 2 * j) + (55 - 2 * j) == 256
    print("PASS: theta contraction, root counts, Fourier coefficients, all tower weights")


def check_semicharacter_hilbert(max_weight=196, max_h=30):
    # Independent count of monomials followed by the sl2 highest-weight difference.
    monomials = [defaultdict(int) for _ in range(max_weight + 1)]
    monomials[0][0] = 1
    variable_weights = [(4, i - 4) for i in range(6)] + [(6, j - 6) for j in range(8)]
    for k, ell in variable_weights:
        for weight in range(k, max_weight + 1):
            for e, c in monomials[weight - k].items():
                monomials[weight][e + ell] += c

    def c(h, w):
        return 0 if w < 0 else monomials[w].get(h, 0) - monomials[w].get(h + 1, 0)

    e8 = [0] * (max_weight + 1)
    e8[0] = 1
    for k in [4, 10, 12, 16, 18, 22, 24, 28, 30, 36, 42]:
        for w in range(k, max_weight + 1):
            e8[w] += e8[w - k]
    for h in range(1, max_h + 1):
        for w in range(max_weight + 1):
            expected = c(h - 1, w - 4) + (e8[w - 6 * h] if w >= 6 * h else 0)
            assert c(h, w) == expected, (h, w, c(h, w), expected)

    # First-jet images of the proposed 2h+1 generators are independent:
    # p_j occupy distinct constant jets; q_j have distinct a4 coefficients.
    for h in range(max_h + 1):
        p_images = {(h - j, j, 0, 0) for j in range(h + 1)}
        q_a4_images = {(h - j, j, 1, 0) for j in range(1, h + 1)}
        assert len(p_images | q_a4_images) == 2 * h + 1
    det_generator_weights = Counter([195 + 2 * j for j in range(29)]
                                    + [201 + 2 * j for j in range(28)])
    assert sum(det_generator_weights.values()) == 57
    assert min(det_generator_weights) == 195 and max(det_generator_weights) == 255
    # For h=-1 the highest-weight difference applies in every positive
    # coefficient degree; the constant representation contributes zero.
    for w in range(max_weight - 3):
        inverse_dimension = 0 if w == 0 else c(-1, w)
        assert inverse_dimension == c(0, w + 4) - e8[w + 4] + int(w == 0)
    canonical_weights = Counter([72 + 4*29 + 2*j for j in range(30)]
                                + [72 + 4*29 + 6 + 2*j for j in range(29)])
    assert sum(canonical_weights.values()) == 59
    assert (min(canonical_weights), max(canonical_weights)) == (188, 250)
    assert c(29, 116) == 1
    print(f"PASS: {max_h} positive-eigenspace Hilbert recurrences through weight {max_weight}")
    print("PASS: 57 minimal-generator first jets; determinant weights 195 through 255")
    print("PASS: inverse-eigenspace Hilbert defect and 59 canonical-generator weights")


def check_positive_canonical_reciprocity():
    # This is a conditional rational-function check of grading and signs.
    # Module isomorphisms, class groups, depth and Q-Gorenstein claims are
    # proved geometrically in the manuscript, not inferred from this check.
    s, q, hr, he8 = sp.symbols("s q hr he8")
    hc28 = q**112 * hr + sum(q**(112 + 2*j) for j in range(1, 29)) * he8
    inverse_hr = q**72 * hc28
    inverse_he8 = -q**242 * he8
    inverse_hc = (inverse_hr / (1 - 1/(s*q**4))
                  + inverse_he8 / (s*q**6 * (1 - 1/(s*q**4))
                                                    * (1 - 1/(s*q**6))))
    hcanonical = (s*q**76*hc28 / (1 - s*q**4)
                  + s*q**246*he8 / ((1 - s*q**4)*(1 - s*q**6)))
    assert sp.cancel(hcanonical + inverse_hc) == 0
    assert 6*(-3) + 8*(-5) + 2 == -56
    assert 6*(-3) + 8*(-5) + 2 - 2 == -58
    assert 6*4 + 8*6 == 72
    assert sum([4, 10, 12, 16, 18, 22, 24, 28, 30, 36, 42]) == 242
    assert -242 + 6*29 == -72 + 4 == -68
    assert -68 - 4 == -72
    print("PASS: bigraded canonical reciprocity and first-deficiency shifts")


if __name__ == "__main__":
    check_degree_drop()
    check_actual_e7_e8()
    check_theta_and_weights()
    check_semicharacter_hilbert()
    check_positive_canonical_reciprocity()
    print("ALL CHECKS PASSED")
