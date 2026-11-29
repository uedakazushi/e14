#!/usr/bin/env python3
"""Exact cyclic ages of the positive boundary phases in the geometry paper.

The character lists are derived from the coefficient slice, after quotienting
the common reflection c -> -c and writing C=c^2.  It also checks the three coefficient gauges, all Cox supports and divisor
characters. This checks finite rational arithmetic, not Luna's theorem, global
descent, the geometric chart identifications, or canonical-model uniqueness.
"""

from collections import Counter
from fractions import Fraction
from math import gcd
from itertools import product


def slice_coordinates(special):
    # Entries: (name, effective torus weight, residual finite character).
    if special in ("general", "j0"):
        ca = int(special == "j0")
        return [
            ("z", 0, ca), ("A", 1, ca), ("B", 1, 0), ("C", 2, 0),
            *[(f"a{i}", i - 4, ca) for i in range(4)],
            *[(f"b{i}", i - 6, 0) for i in range(5)],
        ]
    assert special == "j1728"
    return [
        ("z", 0, 1), ("A", 1, 0), ("B", 1, 1), ("C", 2, 1),
        *[(f"a{i}", i - 4, 0) for i in range(3)],
        *[(f"b{i}", i - 6, 1) for i in range(6)],
    ]


def chart_characters(special, chart, e7=False):
    # The stabilizer generator is (tau=exp(2*pi*i*t), k=exp(2*pi*i*s)).
    # k denotes the residual group after the reflection quotient, not the
    # original Hodge scalar of order 2, 6, or 4.
    generators = {
        "general": {"A": (1, 0, 0), "B": (1, 0, 0), "C": (2, 1, 0)},
        "j0": {"A": (3, -1, 1), "B": (3, 0, 1), "C": (6, 3, 2)},
        "j1728": {"A": (2, 0, 1), "B": (2, 1, 1), "C": (4, 1, 2)},
    }
    order, torus, finite = generators[special][chart]
    rows = slice_coordinates(special)
    gauge = next(row for row in rows if row[0] == chart)
    assert (torus * gauge[1] + finite * gauge[2]) % order == 0
    remaining = [row for row in rows if row[0] != chart and not (e7 and row[0] == "C")]
    exponents = [(torus * w + finite * c) % order for _, w, c in remaining]
    assert len(exponents) == (11 if e7 else 12)
    ages = [sum((Fraction(k * a, order) % 1 for a in exponents), Fraction())
            for k in range(1, order)]
    for k in range(1, order):
        # Faithful and without residual quasireflections, for every power.
        assert sum((k * a) % order != 0 for a in exponents) >= 2
        assert ages[k - 1] > 1
    return order, dict(sorted(Counter(exponents).items())), ages


def verify_boundary_phase_weights():
    marks = (1, 2, 2, 3, 3, 4, 4, 5, 6)
    assert sum(marks) == 30
    first_f = tuple(-2 * (i - 4) + 2 for i in range(4))
    first_g = tuple(-2 * (j - 6) + 3 for j in range(8))
    assert tuple(sorted(first_f + first_g)) == (
        1, 3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15
    )
    assert -2 * 2 + 3 == -1  # C in the A=1 gauge.
    c_f = tuple(-3 * (i - 4) + 2 * 2 for i in range(6))
    c_g = tuple(-3 * (j - 6) + 2 * 3 for j in range(7))
    assert tuple(sorted(c_f + c_g)) == (
        1, 4, 6, 7, 9, 10, 12, 13, 15, 16, 18, 21, 24
    )
    second_f = tuple(-3 * (i - 4) + 2 for i in range(5))
    second_g = tuple(-3 * (j - 6) + 3 for j in range(6))
    assert tuple(sorted(second_f + second_g)) == (
        2, 5, 6, 8, 9, 11, 12, 14, 15, 18, 21
    )
    assert -3 * 1 + 2 == -1 and -3 * 2 + 3 == -3

    # Cone membership in R^2, using exact integer determinants.
    def det(v, w):
        return v[0] * w[1] - v[1] * w[0]

    def contains(vectors, theta):
        for v in vectors:
            if det(v, theta) == 0 and v[0] * theta[0] + v[1] * theta[1] > 0:
                return True
        for v in vectors:
            for w in vectors:
                delta = det(v, w)
                if delta and det(theta, w) * delta >= 0 and det(v, theta) * delta >= 0:
                    return True
        return False

    vectors = ((-1, 0), (1, 0), (1, 1), (2, 3), (0, -1))
    for support in product((False, True), repeat=5):
        negative, B, a, b, eps = support
        present = [w for active, w in zip(support, vectors) if active]
        assert contains(present, (2, 1)) == ((a or b) and (B or eps))
        assert contains(present, (1, 1)) == (a or (b and (B or eps)))

    # Cox columns: y=(-d,0), B=(1,0), a=(1,1), b=(2,3), eps=(0,-1).
    weight_A = (0 + 1, -1 + 1)
    weight_C = (3 * 0 + 2, 3 * (-1) + 3)
    assert weight_A == (1, 0) and weight_C == (2, 0)
    D7, D8 = (2, 3), (0, -1)
    assert (D7[0] + 3 * D8[0], D7[1] + 3 * D8[1]) == (2, 0)
    assert (D7[0] + D8[0], D7[1] + D8[1]) == (2, 2)
    K = (sum(marks) - 1 - 1 - 2, -1 - 3 + 1)
    assert K == (26, -3)
    assert K == (13 * 2 + 3 * D8[0], 13 * 0 + 3 * D8[1])
    assert K[0] - K[1] == 29
    assert D7[0] - D7[1] == -1 and D8[0] - D8[1] == 1

    # After a=1, compensate its finite character with the second torus.
    for order, chi_A, chi_B, chi_C, expected in [
        (3, 1, 0, 0, (0, 0, 1)),
        (2, 0, 1, 1, (1, 1, 0)),
    ]:
        chi_n = (chi_C - 3 * chi_A) % order
        chi_P = chi_B
        chi_Q = chi_A
        assert (chi_n, chi_P, chi_Q) == expected
        # Boundary invariant coordinates s=nP, eps=nQ.
        assert (chi_n + chi_P) % order == 0
        assert (chi_n + chi_Q) % order == 1

    print("PASS: all three effective coefficient gauges")
    print("PASS: all 32 Cox supports in the chamber and wall")
    print("PASS: mirror pullback, Hodge/meromorphic class and canonical class 29")
    print("PASS: finite characters of the graph at j=0 and j=1728")


def main():
    verify_boundary_phase_weights()
    expected = {
        ("general", "C"): (2, {0: 6, 1: 6}, [3]),
        ("j0", "A"): (3, {0: 3, 1: 4, 2: 5}, [Fraction(14, 3), Fraction(13, 3)]),
        ("j0", "B"): (3, {0: 6, 1: 6}, [2, 4]),
        ("j0", "C"): (6, {0: 3, 2: 3, 3: 3, 5: 3}, [5, 4, 3, 2, 4]),
        ("j1728", "A"): (2, {0: 3, 1: 9}, [Fraction(9, 2)]),
        ("j1728", "B"): (2, {0: 5, 1: 7}, [Fraction(7, 2)]),
        ("j1728", "C"): (4, {0: 3, 1: 4, 2: 3, 3: 2}, [4, 3, 5]),
    }
    for special in ("general", "j0", "j1728"):
        for chart in ("A", "B", "C"):
            actual = chart_characters(special, chart)
            if (special, chart) in expected:
                assert actual == expected[special, chart]
            else:
                assert actual == (1, {0: 12}, [])
            print(f"E6 {special:7s} {chart}: mu_{actual[0]}, "
                  f"multiplicities={actual[1]}, ages={[str(a) for a in actual[2]]}")
        for chart in ("A", "B"):
            order, mult, ages = chart_characters(special, chart, e7=True)
            print(f"E7 {special:7s} {chart}: mu_{order}, "
                  f"multiplicities={mult}, ages={[str(a) for a in ages]}")
    d = (1, 2, 2, 3, 3, 4, 4, 5, 6)
    assert sum(d) == 30
    assert sum(d) - sum((1, 1, 2)) == 26 == 13 * 2
    assert sum(d) - sum((1, 1)) == 28
    # The graph wall has negative weights (d,1), positives (1,1).
    assert sum(d) + 1 - 2 == 29
    assert gcd(*d) == 1
    print("PASS: all positive-phase cyclic ages are >1, including both special j values")
    print("PASS: E6/E7 canonical characters 26/28 and graph-wall character 29")


if __name__ == "__main__":
    main()
