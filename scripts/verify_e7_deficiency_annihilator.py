#!/usr/bin/env python3
"""Exact checks for the annihilator and nilpotence witness of the E7 CM quotient.

2026-11-30 / v1.0.  The all-n proof is in e7def:generic-length of
papers/sections/e7_restriction.tex.  This independent integer calculation
checks the invariant identities and their Cech action for specified small n;
it does not infer an all-n theorem from finite samples, compute a minimal
generating set of the contracted ideal, or compute Ann(E_h) with torsion.

No symbolic-algebra package or input certificate is required.  Laurent
monomials with nonnegative a5 or b7 exponent are discarded in the Cech
quotient B[a5^-1,b7^-1]/(B[a5^-1]+B[b7^-1]).  Optional JSON belongs in build/.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
import json
from pathlib import Path

VARIABLES = tuple(f"a{i}" for i in range(6)) + tuple(f"b{j}" for j in range(8))
SIZE = len(VARIABLES)
A, B = 5, 13
ELL = tuple(i - 4 for i in range(6)) + tuple(j - 6 for j in range(8))
HODGE = (4,) * 6 + (6,) * 8
ONE = {(0,) * SIZE: 1}


def monomial(**powers):
    return {tuple(powers.get(name, 0) for name in VARIABLES): 1}


def add(*terms):
    result = defaultdict(int)
    for coefficient, poly in terms:
        for mon, value in poly.items():
            result[mon] += coefficient * value
    return {mon: value for mon, value in result.items() if value}


def multiply(left, right):
    result = defaultdict(int)
    for lm, lc in left.items():
        for rm, rc in right.items():
            result[tuple(x + y for x, y in zip(lm, rm))] += lc * rc
    return {mon: value for mon, value in result.items() if value}


def power(poly, exponent):
    assert exponent >= 0
    result = ONE
    for _ in range(exponent):
        result = multiply(result, poly)
    return result


def derivative(poly):
    result = defaultdict(int)
    for mon, coefficient in poly.items():
        for index, exponent in enumerate(mon):
            if not exponent or index in (A, B):
                continue
            target = list(mon)
            target[index] -= 1
            target[index + 1] += 1
            factor = index + 1 if index < 6 else index - 5
            result[tuple(target)] += coefficient * exponent * factor
    return {mon: value for mon, value in result.items() if value}


def zero_specialization(poly, *indices):
    return {mon: value for mon, value in poly.items()
            if all(mon[index] == 0 for index in indices)}


def cech(poly):
    return {mon: value for mon, value in poly.items() if mon[A] < 0 and mon[B] < 0}


def act(poly, element):
    return cech(multiply(poly, element))


def homogeneous(poly, weights, target):
    return bool(poly) and all(sum(e * w for e, w in zip(mon, weights)) == target
                              for mon in poly)


def ideal_order(poly):
    return min(mon[A] + mon[B] for mon in poly) if poly else float("inf")


def verify(max_n):
    f = add((2, monomial(a4=2)), (-5, monomial(a3=1, a5=1)))
    g = add((3, monomial(b6=2)), (-7, monomial(b5=1, b7=1)))
    k = add((42, monomial(a3=1, b7=1)),
            (-24, monomial(a4=1, b6=1)), (20, monomial(a5=1, b5=1)))
    theta = add((1, power(k, 2)), (-96, multiply(f, g)))
    leading = add((1440, monomial(a3=1, b6=2)),
                  (-960, monomial(a4=1, b5=1, b6=1)))
    expected_b_zero = add((1, multiply(monomial(a5=1), leading)),
                          (400, monomial(a5=2, b5=2)))

    for invariant, hodge in ((f, 8), (g, 12), (k, 10), (theta, 20)):
        assert not derivative(invariant)
        assert homogeneous(invariant, ELL, 0)
        assert homogeneous(invariant, HODGE, hodge)
    assert not zero_specialization(theta, A, B)
    assert zero_specialization(theta, B) == expected_b_zero
    assert ideal_order(theta) == 1

    # Samples exercise both sides of the pure-denominator detection criterion.
    samples = [ONE, f, g, k, theta, multiply(f, g), multiply(f, theta),
               add((1, multiply(f, theta)), (1, multiply(g, theta))),
               power(theta, 2), power(theta, 3), power(theta, 4)]
    assert all(not derivative(q) and homogeneous(q, ELL, 0) for q in samples)
    rows = []
    for n in range(2, max_n + 1):
        z = monomial(a5=-(n - 1), b7=-1)
        assert homogeneous(z, ELL, -n) and not cech(derivative(z))
        image = z
        for _ in range(n - 2):
            image = act(theta, image)
        expected = act(power(leading, n - 2), monomial(a5=-1, b7=-1))
        assert image == expected and image
        assert homogeneous(image, ELL, -n) and not cech(derivative(image))
        assert not act(theta, image)
        denominators = [monomial(a5=-i, b7=-(n - i)) for i in range(1, n)]
        for q in samples:
            kills = all(not act(q, z_ij) for z_ij in denominators)
            assert kills == (ideal_order(q) >= n - 1)
        rows.append({"n": n, "theta_power": n - 2, "nonzero_terms": len(image),
                     "annihilator_samples": len(samples)})
    return {"version": "2026-11-30/v1.0", "status": "PASS", "max_n": max_n,
            "exact_integer_arithmetic": True, "invariant_identities": 4,
            "theta_ideal_order": ideal_order(theta), "checks": rows,
            "scope": "Finite checks of the all-n manuscript proof; CM quotient only."}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--max-n", type=int, default=12)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if args.max_n < 2:
        parser.error("--max-n must be at least 2")
    report = verify(args.max_n)
    encoded = json.dumps(report, ensure_ascii=False, indent=2) + "\n"
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(encoded, encoding="utf-8")
    print(encoded, end="")


if __name__ == "__main__":
    main()
