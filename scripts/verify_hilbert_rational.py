#!/usr/bin/env python3
"""Verify the exact rational Hilbert series of the coefficient ring R.

The proof uses the three exterior u-poles of the constant-term integrand
in papers/sections/invariants.tex, not interpolation of a finite series:

  H_R(t) = t^3 + 1/D_A(t) - t/D_B(t) + t^5/D_C(t),
  D_W(t) = product(1-t^d for d in W).

For the boundary-pole module N=T intersect z^-27 S, the same exterior
residues give H_N=1/D_A-t^28/D_B+t^86/D_C.  An exact polynomial identity
checks t^156 H_N(t) = -H_R(t^-1)+t^-3.

This script checks the residue simplifications, the reduced rational
numerator and denominator, the order and leading coefficient at t=1,
and agreement with the independent sl2-character expansion.  The leading
term +t^3 at infinity obstructs Cohen--Macaulayness in odd dimension 13;
that implication is a mathematical proof, not a finite-weight test.

Usage (from the repository root):
  python scripts/verify_hilbert_rational.py
  python scripts/verify_hilbert_rational.py --max-weight 64 --output /tmp/hilbert.json

Dependencies: Python standard library and SymPy (see requirements.txt).
The optional output is a small summary, not a stored expansion of the
degree-290 numerator.  The code reconstructs that numerator exactly.
"""

import argparse
from collections import Counter
from fractions import Fraction
import json
from math import prod
from pathlib import Path

import sympy as sp

from verify_hilbert import hilbert_coefficients


TERMS = (
    (1, 0, (1, 4, 6, 7, 9, 10, 12, 13, 15, 16, 18, 21, 24)),
    (-1, 1, (1, 2, 6, 8, 10, 12, 14, 16, 18, 20, 22, 26, 30)),
    (1, 5, (2, 3, 4, 10, 12, 16, 18, 22, 24, 28, 30, 36, 42)),
)
POSITIVE_U_DEGREES = (3, 4, 6)
BOUNDARY_POLE_ORDER = 27
BOUNDARY_TERMS = tuple(
    (sign, shift + (d - 3) * BOUNDARY_POLE_ORDER, weights)
    for d, (sign, shift, weights) in zip(POSITIVE_U_DEGREES, TERMS)
)


def exterior_residue_term(d):
    """Normalize minus Res_{u=t^-d} ((1-u^-1) B(t,u) du/u).

    The residue before normalization is
      (1-t^d) / ((1-t^4)(1-t^6)
        * product_{e != d}(1-t^(e-d))
        * product_{r=1..4}(1-t^(4+r*d))
        * product_{s=1..6}(1-t^(6+s*d))).
    Rewrite negative exponents and cancel its numerator Euler factor.
    """
    sign = 1
    shift = 0
    weights = [4, 6]
    for e in POSITIVE_U_DEGREES:
        if e == d:
            continue
        exponent = e - d
        if exponent < 0:
            sign *= -1
            shift -= exponent
            exponent = -exponent
        weights.append(exponent)
    weights.extend(4 + r * d for r in range(1, 5))
    weights.extend(6 + s * d for s in range(1, 7))
    weights.remove(d)
    return sign, shift, tuple(sorted(weights))


def euler_series(weights, max_weight):
    coefficients = [0] * (max_weight + 1)
    coefficients[0] = 1
    for d in weights:
        for k in range(d, max_weight + 1):
            coefficients[k] += coefficients[k - d]
    return coefficients


def rational_coefficients(max_weight):
    answer = [0] * (max_weight + 1)
    if max_weight >= 3:
        answer[3] = 1
    for sign, shift, weights in TERMS:
        if shift > max_weight:
            continue
        values = euler_series(weights, max_weight - shift)
        for k, value in enumerate(values):
            answer[k + shift] += sign * value
    return answer


def boundary_coefficients(max_weight):
    answer = [0] * (max_weight + 1)
    for sign, shift, weights in BOUNDARY_TERMS:
        if shift > max_weight:
            continue
        values = euler_series(weights, max_weight - shift)
        for k, value in enumerate(values):
            answer[k + shift] += sign * value
    return answer


def cyclotomic_multiplicities(weights):
    result = Counter()
    for d in weights:
        result.update(int(n) for n in sp.divisors(d))
    return result


def reduced_fraction():
    """Return N,D with H_R=N/D and N(0)=D(0)=1, plus LCM data."""
    t = sp.Symbol("t")
    denominators = [
        sp.Poly(prod(1 - t**d for d in weights), t)
        for _, _, weights in TERMS
    ]
    multiplicities = Counter()
    for _, _, weights in TERMS:
        multiplicities |= cyclotomic_multiplicities(weights)
    denominator = sp.Poly(
        prod(sp.cyclotomic_poly(n, t) ** multiplicity
             for n, multiplicity in sorted(multiplicities.items())), t
    )
    # Phi_1(t)=t-1, so normalize the common denominator at zero.
    denominator *= int(denominator.eval(0))
    numerator = sp.Poly(t**3, t) * denominator
    for (sign, shift, _), term_denominator in zip(TERMS, denominators):
        numerator += sp.Poly(sign * t**shift, t) * denominator.exquo(term_denominator)
    common_factor = sp.gcd(numerator, denominator)
    assert common_factor.degree() == 0, "Unexpected cyclotomic cancellation"
    assert numerator.eval(0) == denominator.eval(0) == 1
    assert numerator.degree() == 290 and denominator.degree() == 287
    assert numerator.LC() == denominator.LC() == -1
    return numerator, denominator, multiplicities


def verify(max_weight):
    actual_terms = tuple(exterior_residue_term(d) for d in POSITIVE_U_DEGREES)
    assert actual_terms == TERMS

    # For the integrand the orders at zero and infinity are 29 and -4:
    # there is no pole at zero and no residue at infinity.  Hence the
    # constant term is minus the sum of these three exterior residues.
    negative_u_sum = sum(range(1, 5)) + sum(range(1, 7))
    assert negative_u_sum - 2 == 29
    assert -len(POSITIVE_U_DEGREES) - 1 == -4

    numerator, denominator, multiplicities = reduced_fraction()
    assert multiplicities[1] == 13
    leading_at_one = sum(Fraction(sign, prod(weights)) for sign, _, weights in TERMS)
    assert leading_at_one == Fraction(691, 5164940132352000) > 0
    next_at_one = sum(
        Fraction(sign * (sum(weights) - len(weights) - 2 * shift), 2 * prod(weights))
        for sign, shift, weights in TERMS
    )
    assert next_at_one == Fraction(460, 7) * leading_at_one
    # All three residue terms vanish at infinity.  The only polynomial
    # part is +t^3, independently verified by exact polynomial division.
    quotient, remainder = numerator.div(denominator)
    assert quotient == sp.Poly(quotient.gen**3, quotient.gen)
    assert remainder.degree() < denominator.degree()

    # In the even projection the exceptional t^3 term cancels.  Duality
    # for the Cohen--Macaulay even subring makes these the first
    # coefficients of its canonical module (current k-grading).
    first_term = euler_series(TERMS[0][2], 6)
    canonical_initial = {156 + k: first_term[k] for k in range(0, 7, 2)}
    assert canonical_initial == {156: 1, 158: 1, 160: 2, 162: 3}

    # Verify the entire module/reciprocity identity after clearing
    # denominators.  With D(0)=1 and deg D=287, t^287 D(t^-1)=-D(t).
    t = numerator.gen
    boundary_numerator = sp.Poly(0, t)
    assert tuple(shift for _, shift, _ in BOUNDARY_TERMS) == (0, 28, 86)
    for sign, shift, weights in BOUNDARY_TERMS:
        term_denominator = sp.Poly(prod(1 - t**d for d in weights), t)
        boundary_numerator += sp.Poly(sign * t**shift, t) * denominator.exquo(term_denominator)
    denominator_reversed = sp.Poly.from_list(list(reversed(denominator.all_coeffs())), t)
    numerator_reversed = sp.Poly.from_list(list(reversed(numerator.all_coeffs())), t)
    assert denominator_reversed == -denominator
    assert numerator_reversed + denominator == sp.Poly(t**159, t) * boundary_numerator
    boundary_values = boundary_coefficients(max(max_weight, 27))
    assert boundary_values[:28] == euler_series(TERMS[0][2], 27)
    assert boundary_values[:8] == [1, 1, 1, 1, 2, 2, 3, 4]
    assert sum(boundary_values[:8]) == 15

    predicted = rational_coefficients(max_weight)
    independent = hilbert_coefficients(max_weight)
    assert predicted == independent, "Mismatch with independent character expansion"
    assert all(value >= 0 for value in predicted)
    return {
        "formula": "t^3 + 1/D_A - t/D_B + t^5/D_C; D_W=product(1-t^d,d in W)",
        "terms": [dict(sign=sign, shift=shift, weights=weights) for sign, shift, weights in TERMS],
        "reduced_numerator_degree": numerator.degree(),
        "reduced_denominator_degree": denominator.degree(),
        "reduced_denominator_cyclotomic_multiplicities": dict(sorted(multiplicities.items())),
        "numerator_denominator_coprime": True,
        "pole_order_at_one": 13,
        "leading_coefficient_at_one": str(leading_at_one),
        "next_coefficient_at_one": str(next_at_one),
        "polynomial_part_at_infinity": "t^3",
        "even_ring_a_invariant": -156,
        "even_ring_canonical_initial_dimensions": canonical_initial,
        "even_ring_canonical_minimum_generator_lower_bound": 7,
        "boundary_module_formula": "1/D_A - t^28/D_B + t^86/D_C",
        "boundary_module_reciprocity_identity": "t^156 H_N(t) = -H_R(t^-1)+t^-3",
        "boundary_module_agrees_with_T_through_weight": 27,
        "boundary_module_initial_dimensions": boundary_values[:8],
        "boundary_module_minimum_generator_lower_bound_below_weight_8": 15,
        "boundary_module_minimum_generator_lower_bound": 35,
        "boundary_module_generator_bound_source": (
            "15 initial generators plus 20 degrees from the paper\'s axis-evaluation proof; "
            "the geometric/algebraic proof is not machine-verified here"
        ),
        "independent_character_check_through_weight": max_weight,
        "dimensions": predicted,
        "scope": "Coefficient ring R; identification with an automorphic ring is separate.",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--max-weight", type=int, default=32,
                        help="bound for the independent character check (default: 32)")
    parser.add_argument("--output", type=Path, help="optional JSON summary path")
    args = parser.parse_args()
    if args.max_weight < 0:
        parser.error("--max-weight must be nonnegative")
    report = verify(args.max_weight)
    if args.output is not None:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n")
    print("PASS: all three residue simplifications and the exact reduced rational fraction.")
    print("PASS: reduced numerator/denominator degrees 290/287; gcd=1.")
    print("PASS: order-13 pole at t=1; coefficient 691/5164940132352000.")
    print("PASS: polynomial part at infinity is +t^3 (odd-dimensional CM obstruction).")
    print("PASS: boundary-module rational identity; N_k=T_k for k<=27; 15 generators needed below weight 8.")
    print(f"PASS: independent character expansion agrees through weight {args.max_weight}.")
    if args.output is not None:
        print(f"Summary written to {args.output}")


if __name__ == "__main__":
    main()
