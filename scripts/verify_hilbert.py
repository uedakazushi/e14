#!/usr/bin/env python3
"""Verify dim R_k through weight 40 by the sl2-character constant-term formula.

Independently expands inv:hilbert-formula in papers/sections/invariants.tex:
  Hilb_R(t) = CT_u((1-u^-1) B(t,u)) + t^3,
  B = 1 / ((1-t^3*u) * prod_i=0..5(1-t^4*u^(i-4))
                            * prod_j=0..7(1-t^6*u^(j-6))).
Uses integer coefficient arithmetic only, without the derivation matrices or
generator computations in compute_invariants.py. Python standard library only.
"""
from collections import defaultdict


def hilbert_coefficients(max_weight):
    # series[k][ell] is the coefficient of t^k u^ell in the partial product.
    series = [defaultdict(int) for _ in range(max_weight + 1)]
    series[0][0] = 1
    factors = [(3, 1)]
    factors += [(4, i - 4) for i in range(6)]
    factors += [(6, j - 6) for j in range(8)]
    for weight, exponent in factors:
        # Ascending weights multiply by the full geometric series.
        for k in range(weight, max_weight + 1):
            for ell, coefficient in series[k - weight].items():
                series[k][ell + exponent] += coefficient
    dimensions = [p.get(0, 0) - p.get(1, 0) for p in series]
    if max_weight >= 3:
        dimensions[3] += 1  # The exceptional highest-weight -2 contribution.
    return dimensions


if __name__ == "__main__":
    expected = [
        1, 0, 0, 0, 0, 0, 0, 0,  # Weights 0--7.
        1, 0, 1, 0, 2, 1, 3, 1, 5, 3, 7, 4, 11,  # Weights 8--20.
        7, 15, 10, 22, 17, 31, 23, 44, 35, 60, 49, 83,  # Weights 21--32.
        68, 111, 94, 150, 131, 199, 173, 264,  # Weights 33--40.
    ]
    actual = hilbert_coefficients(40)
    assert len(expected) == 41
    for k, (value, target) in enumerate(zip(actual, expected)):
        assert value == target, f"weight {k}: got {value}, expected {target}"
    print("PASS: Hilbert dimensions agree through weight 40.")
