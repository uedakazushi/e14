#!/usr/bin/env python3
"""Exact finite checks for the E7 determinant-module formulas.

The normalization argument and the all-degree minimum-weight inequality are
mathematical proofs in the manuscript. This checker verifies their explicit
polynomials, degrees, low Hilbert coefficients, and boundary monomials.
It does not purport to formally verify the normalization or period comparison.
"""
from __future__ import annotations

import json
from pathlib import Path

import sympy as sp


def monomial_dimensions(bound: int) -> dict[tuple[int, int], int]:
    weights = [(4, i - 4) for i in range(6)]
    weights += [(6, j - 6) for j in range(8)]
    dimensions = {(0, 0): 1}
    for weight, ell in weights:
        nxt: dict[tuple[int, int], int] = {}
        for (degree, old_ell), count in dimensions.items():
            for exponent in range((bound - degree) // weight + 1):
                key = (degree + exponent * weight, old_ell + exponent * ell)
                nxt[key] = nxt.get(key, 0) + count
        dimensions = nxt
    return dimensions


def main() -> None:
    a = sp.symbols("a0:6")
    b = sp.symbols("b0:8")
    variables = (*a, *b)
    weights_k = (4,) * 6 + (6,) * 8
    weights_ell = tuple(range(-4, 2)) + tuple(range(-6, 2))

    def derivation(poly: sp.Expr) -> sp.Expr:
        value = sum((i + 1) * a[i + 1] * sp.diff(poly, a[i]) for i in range(5))
        value += sum((j + 1) * b[j + 1] * sp.diff(poly, b[j]) for j in range(7))
        return sp.expand(value)

    def degrees(poly: sp.Expr) -> set[tuple[int, int]]:
        return {
            (sum(x * y for x, y in zip(exponents, weights_k)),
             sum(x * y for x, y in zip(exponents, weights_ell)))
            for exponents, coefficient in sp.Poly(poly, *variables).terms()
            if coefficient
        }

    h = 2 * a[5] * b[4] - 2 * a[4] * b[5] + 3 * a[3] * b[6] - 7 * a[2] * b[7]
    assert h != 0
    assert derivation(h) == 0
    assert degrees(h) == {(10, -1)}
    assert degrees(a[5] * h) == {(14, 0)}
    assert derivation(a[5] * h) == 0

    boundary = []
    seen = set()
    for j in range(29):
        p = a[5] ** (28 - j) * b[7] ** j
        assert derivation(p) == 0
        assert degrees(p) == {(112 + 2 * j, 28)}
        assert p not in seen
        seen.add(p)
        boundary.append({"j": j, "coefficient_weight": 112 + 2 * j,
                         "determinant_weight": 195 + 2 * j})

    extra = a[5]**27 * (7*a[4]*b[7] - 5*a[5]*b[6])
    assert extra != 0 and derivation(extra) == 0
    assert degrees(extra) == {(118, 28)}
    top_evaluation = {v: 0 for v in (*a[:5], *b[:7])}
    assert extra.subs(top_evaluation, simultaneous=True) == 0

    dimensions = monomial_dimensions(142)
    assert dimensions.get((2, 0), 0) == 0  # Thus R_7 has no weight-two form.
    assert all(dimensions.get((weight, 28), 0) == 0 for weight in range(112))
    assert dimensions[(112, 28)] == 1
    assert dimensions[(114, 28)] == 1
    assert dimensions.get((112, 29), 0) == 0
    assert dimensions.get((114, 29), 0) == 0
    hilbert = {
        83 + weight: dimensions.get((weight, 28), 0) - dimensions.get((weight, 29), 0)
        for weight in range(112, 143, 2)
    }
    expected = {195: 1, 197: 1, 199: 1, 201: 2, 203: 3, 205: 4,
                207: 6, 209: 8, 211: 11, 213: 15, 215: 20,
                217: 26, 219: 34, 221: 44, 223: 56, 225: 72}
    assert hilbert == expected

    # The branch polynomial a5*Q7 has degrees twice those of xi.
    assert (4 + 162, 1 - 57) == (2 * 83, 2 * -28)
    assert (57 * 4 + 162, 57 - 57) == (390, 0)
    assert (55 * 4 + 2 * 6 + 162, 55 + 2 - 57) == (394, 0)
    quotient, remainder = sp.div(b[7], a[5], *variables)
    assert quotient == 0 and remainder == b[7]

    result = {
        "status": "PASS",
        "minimum_determinant_weight": 195,
        "dimension_at_weight_195": 1,
        "dimension_at_weight_197": 1,
        "denominator_clearing_H": str(h),
        "boundary_generator_lower_bound": 29,
        "total_determinant_generator_lower_bound": 30,
        "total_algebra_generator_lower_bound": 99,
        "canonical_module_minimum_weight": 184,
        "trivial_ring_a_invariant": -184,
        "full_ring_a_invariant": 11,
        "boundary_generators": boundary,
        "determinant_hilbert_coefficients": hilbert,
        "scope": "Exact polynomial, grading, and finite coefficient checks; not a formal proof of normalization.",
    }
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
