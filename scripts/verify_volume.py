#!/usr/bin/env python3
"""Compare the coefficient-ring Hilbert leading term with the HM volume.

Uses Gritsenko--Hulek--Sankaran (2007), Proposition 1.2, Theorem 3.1,
and local density formulae (10)--(11).  It checks the determinant,
3-adic ranks, and the mod-2 quadratic type directly, then evaluates
the Bernoulli-number formula for Q=2U+E8(-1)+A2(-1).
The independent Hilbert coefficient is read from verify_hilbert_rational.
This equality of leading terms does not establish the period comparison.

Run: python scripts/verify_volume.py
Dependencies: SymPy; see requirements.txt.
"""

from fractions import Fraction
from itertools import product
from math import prod

import sympy as sp

from verify_hilbert_rational import TERMS


def gram_matrix():
    u = sp.Matrix([[0, 1], [1, 0]])
    e8 = -2 * sp.eye(8)
    # Arms of lengths 1,2,4 at vertex 2: the E8 diagram.
    for i, j in [(i, i + 1) for i in range(6)] + [(2, 7)]:
        e8[i, j] = e8[j, i] = 1
    a2 = sp.Matrix([[-2, 1], [1, -2]])
    return sp.diag(u, u, e8, a2)


def rank_mod_p(matrix, prime):
    a = [[int(x) % prime for x in row] for row in matrix.tolist()]
    row = 0
    for col in range(len(a[0])):
        pivot = next((j for j in range(row, len(a)) if a[j][col]), None)
        if pivot is None:
            continue
        a[row], a[pivot] = a[pivot], a[row]
        inv = pow(a[row][col], -1, prime)
        a[row] = [(x * inv) % prime for x in a[row]]
        for j in range(len(a)):
            if j != row and a[j][col]:
                scale = a[j][col]
                a[j] = [(x - scale * y) % prime for x, y in zip(a[j], a[row])]
        row += 1
    return row


def quadratic_zeros_mod_two(matrix):
    n = matrix.rows
    diagonal = [int(matrix[i, i]) // 2 for i in range(n)]
    pairs = [(i, j, int(matrix[i, j])) for i in range(n)
             for j in range(i + 1, n) if matrix[i, j]]
    count = 0
    for x in product((0, 1), repeat=n):
        value = sum(diagonal[i] * x[i] for i in range(n))
        value += sum(b * x[i] * x[j] for i, j, b in pairs)
        count += value % 2 == 0
    return count


def verify():
    gram = gram_matrix()
    assert gram.det() == 3
    assert rank_mod_p(gram, 2) == 14
    assert rank_mod_p(gram, 3) == 13
    zeros = quadratic_zeros_mod_two(gram)
    assert zeros == 2**13 - 2**6 == 8128  # nonsplit even 2-adic form

    # alpha_p=P_p(6)*(1-chi_{-3}(p)*p^-7), p != 2,3.
    # At 2 there is an extra 2^14; at 3 an extra 2*3.
    euler_correction = sp.Rational(1, 2**14 * 6)
    projective_index = 2  # PO(Q):P Gamma; -id is not stable
    bernoulli_product = sp.prod(abs(sp.bernoulli(2*i)) / (2*i)
                               for i in range(1, 7))
    b7_chi = 3**6 * (sp.bernoulli(7, sp.Rational(1, 3))
                     - sp.bernoulli(7, sp.Rational(2, 3)))
    l_negative_six = -b7_chi / 7
    assert b7_chi == sp.Rational(98, 3)
    assert l_negative_six == sp.Rational(-14, 3)

    # Pair the gamma factors with zeta(2),...,zeta(12), then apply
    # the odd-character functional equation.  Evaluate the factor
    # from gamma values independently of the target rational volume.
    archimedean_factor = sp.simplify(
        3 * sp.gamma(7) * sp.gamma(sp.Rational(-5, 2))
        / (sp.sqrt(sp.pi) * sp.gamma(4))
    )
    assert archimedean_factor == -192
    volume = sp.factor(2 * projective_index * euler_correction
                       * archimedean_factor * bernoulli_product * l_negative_six)
    assert volume == sp.Rational(691, 10329880264704000)
    hilbert_leading = sum(Fraction(sign, prod(weights))
                         for sign, _, weights in TERMS)
    assert 2 * volume == sp.Rational(hilbert_leading.numerator,
                                    hilbert_leading.denominator)
    return zeros, volume, hilbert_leading


if __name__ == "__main__":
    zeros, volume, leading = verify()
    print("PASS: determinant 3, mod-2 rank 14, mod-3 rank 13.")
    print(f"PASS: mod-2 quadratic form is nonsplit ({zeros} zeros).")
    print("PASS: B_(7,chi_-3)=98/3 and L(-6,chi_-3)=-14/3.")
    print(f"PASS: HM volume of Gamma is {volume}.")
    print(f"PASS: both dimension leading terms have numerator coefficient {leading}.")
    print("Scope: independent asymptotic consistency, not a proof of R=A(Gamma).")
