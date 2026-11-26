#!/usr/bin/env python3
"""Exact algebra checks for the H6 local comparison (2026-11-26).

This checks finite algebraic identities and root data, not the ADE period theorem.
Run: python scripts/verify_h6_local.py  (requires SymPy).
"""
from collections import deque
from functools import reduce
from math import gcd
import sympy as S


def check_jacobian_presentation():
    t, cfun, dfun = S.symbols("t C D")
    matrix = S.Matrix([[t**4 * cfun, -t**5 * dfun],
                       [t**2, t**4 * cfun]])
    expected = t**7 * (dfun + t * cfun**2)
    assert S.expand(matrix.det() - expected) == 0
    solution = matrix.inv() * S.Matrix([t**4, 0])
    assert S.simplify(solution[0] - t*cfun/(dfun+t*cfun**2)) == 0
    assert S.simplify(solution[1] + 1/(t*(dfun+t*cfun**2))) == 0
    # The second entry has a pole at t=0 when D(0) != 0.
    # This is the exact obstruction to [t^4]=0 in the local Jacobian algebra.
    print("Jacobian module: det = t^7(D+tC^2); [t^4] requires a pole and is nonzero.")


def check_e7_e6():
    gram = 2*S.eye(7)
    # Central vertex 0; arm lengths 1,2,3. Delete vertex 6 to get E6.
    for i, j in [(0,1), (0,2), (2,3), (0,4), (4,5), (5,6)]:
        gram[i,j] = gram[j,i] = -1
    assert gram.det() == 2 and gram[:6,:6].det() == 3
    v = 2*gram.inv()[:,6]
    assert list(v) == [6,3,4,2,5,4,3]
    assert (v.T*gram*v)[0] == 6
    assert reduce(gcd, map(int, v)) == 1
    inclusion = S.eye(7)
    inclusion[:,6] = v
    assert abs(inclusion.det()) == 3
    # This is divisibility in E7, deliberately distinct from divisibility in Q.
    assert reduce(gcd, map(int, gram*v)) == 2

    positive_permutation = [0,1,4,5,2,3]
    longest_e6 = S.zeros(7)
    for i,j in enumerate(positive_permutation):
        longest_e6[j,i] = -1
    for j in range(7):
        longest_e6[j,6] = (
            v[j] - sum(longest_e6[j,i]*v[i] for i in range(6))
        ) / v[6]
    normalizer = -longest_e6
    assert all(x.q == 1 for x in normalizer)
    assert normalizer.T*gram*normalizer == gram
    assert normalizer**2 == S.eye(7)
    assert normalizer*v == -v

    roots = set()
    queue = deque()
    for i in range(7):
        alpha = tuple(int(i==j) for j in range(7))
        roots.add(alpha)
        queue.append(alpha)
    while queue:
        alpha = queue.popleft()
        for i in range(7):
            pairing = sum(int(gram[i,j])*alpha[j] for j in range(7))
            beta = list(alpha)
            beta[i] -= pairing
            beta = tuple(beta)
            if beta not in roots:
                roots.add(beta)
                queue.append(beta)
    assert len(roots) == 126
    orthogonal = [alpha for alpha in roots if alpha[6] == 0]
    assert len(orthogonal) == 72
    assert sum(alpha[6] == 1 for alpha in roots) == 27
    assert sum(alpha[6] == -1 for alpha in roots) == 27
    assert all(tuple(normalizer*S.Matrix(alpha)) in roots for alpha in roots)
    print("E7/E6: determinants 2/3, primitive complement norm 6, index 3.")
    print("Roots: 126 = 72 + 27 + 27; normalizer involution swaps E6 arms and reverses L.")
    print("Local div_E7(v)=2; div_Q(v)=3 follows from K3 discriminant gluing, as proved in text.")


def check_weights():
    weights = {"z":9, "y":6, "t":4}
    assert 2*weights["z"] == 3*weights["y"] == weights["y"]+3*weights["t"] == 18
    assert 18 - 4*weights["t"] == 2
    assert weights["t"]+weights["y"]-weights["z"] == 1
    invariant_degrees = (2,6,8,10,12,14,18)
    assert all(d%2 == 0 for d in invariant_degrees)
    print("Weights: b has weight 2; residue two-form and Cartan parameter have weight 1.")


if __name__ == "__main__":
    check_jacobian_presentation()
    check_e7_e6()
    check_weights()
    print("All exact finite checks passed; external analytic theorems are not machine-verified.")
