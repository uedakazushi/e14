#!/usr/bin/env python3
"""Exact checks for the actual mu_4 period point and its coarse local ideals.

Only the Python standard library is required.  All matrix computations use
fractions; no numerical eigenvalues or floating-point arithmetic are used.

The script checks the integral isometry in an explicit E8 basis, its extension
to 2U + E8(-1), the characteristic polynomial, the tangent/normal character
arithmetic, and the finite degree-two generator counts.  The existence of a
very general period with exact stabilizer mu_4, as well as generation and
minimality of the complete invariant ideals, is proved in papers/sections/coarse_modular_varieties.tex.
In particular, the script does NOT infer generation of an infinite ideal from
enumeration in a bounded range.
"""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import comb


def matrix(rows):
    return [[F(entry) for entry in row] for row in rows]


def identity(size):
    return [[F(i == j) for j in range(size)] for i in range(size)]


def transpose(a):
    return [list(row) for row in zip(*a)]


def multiply(a, b):
    assert len(a[0]) == len(b)
    return [
        [sum((a[i][k] * b[k][j] for k in range(len(b))), F(0))
         for j in range(len(b[0]))]
        for i in range(len(a))
    ]


def scaled(a, scalar):
    return [[scalar * entry for entry in row] for row in a]


def add(a, b):
    return [[x + y for x, y in zip(arow, brow)] for arow, brow in zip(a, b)]


def trace(a):
    return sum((a[i][i] for i in range(len(a))), F(0))


def inverse_and_determinant(a):
    size = len(a)
    augmented = [row[:] + unit for row, unit in zip(a, identity(size))]
    determinant = F(1)
    for column in range(size):
        pivot = next(i for i in range(column, size) if augmented[i][column])
        if pivot != column:
            augmented[column], augmented[pivot] = augmented[pivot], augmented[column]
            determinant = -determinant
        entry = augmented[column][column]
        determinant *= entry
        augmented[column] = [value / entry for value in augmented[column]]
        for row in range(size):
            if row != column:
                coefficient = augmented[row][column]
                augmented[row] = [
                    x - coefficient * y
                    for x, y in zip(augmented[row], augmented[column])
                ]
    return [row[size:] for row in augmented], determinant


def block_diagonal(a, b):
    return ([row + [F(0)] * len(b) for row in a]
            + [[F(0)] * len(a) + row for row in b])


def characteristic_polynomial(a):
    """Monic coefficients in descending order, by Faddeev--LeVerrier."""
    size = len(a)
    unit = identity(size)
    b = unit
    coefficients = [F(1)]
    for k in range(1, size + 1):
        ab = multiply(a, b)
        coefficient = -trace(ab) / k
        coefficients.append(coefficient)
        b = add(ab, scaled(unit, coefficient))
    assert all(entry == 0 for row in b for entry in row)
    return coefficients


def show_integer_matrix(label, a):
    assert all(entry.denominator == 1 for row in a for entry in row)
    print(label)
    for row in a:
        print("  " + " ".join(f"{int(entry):2d}" for entry in row))


def check_lattice_and_characters():
    # The eight rows below are the basis vectors (columns of B).
    # a1=(e1-e2-e3-e4-e5-e6-e7+e8)/2;
    # a2=e1+e2, a3=-e1+e2, a4=-e2+e3, ..., a8=-e6+e7.
    basis_vectors = matrix([
        [F(1, 2), F(-1, 2), F(-1, 2), F(-1, 2),
         F(-1, 2), F(-1, 2), F(-1, 2), F(1, 2)],
        [1, 1, 0, 0, 0, 0, 0, 0],
        [-1, 1, 0, 0, 0, 0, 0, 0],
        [0, -1, 1, 0, 0, 0, 0, 0],
        [0, 0, -1, 1, 0, 0, 0, 0],
        [0, 0, 0, -1, 1, 0, 0, 0],
        [0, 0, 0, 0, -1, 1, 0, 0],
        [0, 0, 0, 0, 0, -1, 1, 0],
    ])
    for vector in basis_vectors:
        integral = all(entry.denominator == 1 for entry in vector)
        shifted = [entry - F(1, 2) for entry in vector]
        if integral:
            assert sum(vector) % 2 == 0
        else:
            assert all(entry.denominator == 1 for entry in shifted)
            assert sum(shifted) % 2 == 0
    b = transpose(basis_vectors)
    b_inverse, determinant = inverse_and_determinant(b)
    assert abs(determinant) == 1  # E8 has covolume one.
    gram_e8 = multiply(transpose(b), b)
    assert inverse_and_determinant(gram_e8)[1] == 1
    assert all(gram_e8[i][i] == 2 for i in range(8))

    j_standard = [[F(0) for _ in range(8)] for _ in range(8)]
    for i in range(4):
        j_standard[2 * i][2 * i + 1] = F(-1)
        j_standard[2 * i + 1][2 * i] = F(1)
    j_e8 = multiply(multiply(b_inverse, j_standard), b)
    assert all(entry.denominator == 1 for row in j_e8 for entry in row)
    assert multiply(j_e8, j_e8) == scaled(identity(8), -1)
    assert multiply(multiply(transpose(j_e8), gram_e8), j_e8) == gram_e8

    gram_2u = matrix([[0, 1, 0, 0], [1, 0, 0, 0],
                     [0, 0, 0, 1], [0, 0, 1, 0]])
    j_2u = matrix([[0, 0, -1, 0], [0, 0, 0, -1],
                   [1, 0, 0, 0], [0, 1, 0, 0]])
    j_n = block_diagonal(j_2u, j_e8)
    gram_n = block_diagonal(gram_2u, scaled(gram_e8, -1))
    assert multiply(j_n, j_n) == scaled(identity(12), -1)
    assert multiply(multiply(transpose(j_n), gram_n), j_n) == gram_n
    expected_characteristic = [F(comb(6, k // 2)) if k % 2 == 0 else F(0)
                               for k in range(13)]
    assert characteristic_polynomial(j_n) == expected_characteristic

    show_integer_matrix("Twice the E8 basis vectors (rows):", scaled(basis_vectors, 2))
    show_integer_matrix("E8 Gram matrix:", gram_e8)
    show_integer_matrix("J in this integral E8 basis:", j_e8)
    print("PASS: J_E8 integral, J_E8^T G_E8 J_E8 = G_E8, J_E8^2 = -I.")
    print("PASS: J_N^T G_N J_N = G_N, J_N^2 = -I, charpoly(J_N)=(T^2+1)^6.")

    # Characters of mu_4 are recorded by the exponent of i in Z/4.
    # The perfect pairing V_i x V_-i removes one dimension from each
    # in L^perp/L; tensor with L^dual subtracts the Hodge exponent 1.
    hodge_exponent = 1
    eigenspace_dimensions = {1: 6, 3: 6}
    tangent = Counter()
    for exponent, dimension in eigenspace_dimensions.items():
        tangent[(exponent - hodge_exponent) % 4] += dimension - 1
    assert dict(tangent) == {0: 5, 2: 5}
    normal_exponent = (-hodge_exponent) % 4
    invariant_exponents = {
        "u": (2 * normal_exponent) % 4,
        "v": (3 * normal_exponent) % 4,
    }
    assert invariant_exponents == {"u": 2, "v": 1}
    assert 2 * invariant_exponents["u"] % 4 == 0
    assert 2 * invariant_exponents["v"] % 4 == 2
    w_exponent = 2 * invariant_exponents["v"] % 4
    assert w_exponent == 2  # w=v^2 is J-odd.
    assert all(2 * exponent % 4 == 0 for exponent in tangent)  # J^2 fixes the tangent.
    print("PASS: tangent J-characters +1 (multiplicity 5), -1 (multiplicity 5).")
    print("PASS: normal J-character -i; degree-(2,3) invariants transform as (-u,i*v).")
    print("PASS: J^2 fixes (s,u), negates v; residual J negates (s,u,w=v^2).")


def quadratic_generators(variables, vanishing_variables):
    return [
        pair
        for pair in combinations_with_replacement(variables, 2)
        if any(variable in vanishing_variables for variable in pair)
    ]


def check_quadratic_counts():
    s = tuple(f"s{i}" for i in range(1, 6))
    tests = [
        ("M7 in M6", s + ("u", "w"), {"w"}, 7),
        ("M8 in M7", s + ("u",), {"u"}, 6),
        ("M8 in M6", s + ("u", "w"), {"u", "w"}, 13),
    ]
    for label, variables, vanishing, expected_count in tests:
        generators = quadratic_generators(variables, vanishing)
        assert len(generators) == expected_count
        assert len(set(generators)) == expected_count
        print(f"{label}: {len(generators)} independent quadratic monomials")
        print("  " + ", ".join("*".join(pair) for pair in generators))


if __name__ == "__main__":
    check_lattice_and_characters()
    check_quadratic_counts()
