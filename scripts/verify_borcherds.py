"""Exact finite checks for Q = 2U + E8(-1) + A2(-1).

No third-party dependencies.  This checks finite root counts and the
coefficients in the explicit modular obstruction; it is not a formal proof
of the modularity or of the Borcherds lifting theorem.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product


def e8_roots_scaled_by_two():
    roots = []
    for i, j in combinations(range(8), 2):
        for a, b in product((-2, 2), repeat=2):
            r = [0] * 8
            r[i], r[j] = a, b
            roots.append(tuple(r))
    for r in product((-1, 1), repeat=8):
        if sum(x == -1 for x in r) % 2 == 0:
            roots.append(r)
    assert len(set(roots)) == 240
    return roots


def projection_counts():
    projections = Counter()
    for r in e8_roots_scaled_by_two():
        mean = Fraction(sum(r[:3]), 6)
        projection = tuple(Fraction(v, 2) - mean for v in r[:3])
        projections[projection] += 1
    zero = (Fraction(0),) * 3
    assert projections[zero] == 72
    norm_counts = Counter()
    for p, count in projections.items():
        norm = sum(x * x for x in p)
        norm_counts[norm] += count
        if norm == Fraction(2, 3):
            assert count == 27
        elif norm == 2:
            assert count == 1
        else:
            assert norm == 0
    assert norm_counts == {Fraction(0): 72, Fraction(2): 6,
                           Fraction(2, 3): 162}
    return projections, norm_counts


def a2_theta_leading_terms():
    theta = [Counter(), Counter()]
    # This finite box contains every vector with q(x) <= 4/3:
    # q(x,y) >= (x*x+y*y)/2.
    for a, b in product(range(-3, 4), repeat=2):
        for mu in (0, 1):
            x = Fraction(a) + Fraction(2 * mu, 3)
            y = Fraction(b) + Fraction(mu, 3)
            norm_half = x * x - x * y + y * y
            if norm_half <= Fraction(4, 3):
                theta[mu][norm_half] += 1
    assert theta[0][0] == 1 and theta[0][1] == 6
    assert theta[1][Fraction(1, 3)] == 3
    assert theta[1][Fraction(4, 3)] == 3
    return theta


def main():
    _, counts = projection_counts()
    theta = a2_theta_leading_terms()
    # D_1 theta_0 = -1/12 + (15/2) q + ...
    g_zero_q = 6 - 504 + 12 * (Fraction(15, 2) - 20)
    g_nonzero_q_third = 3 + 12 * Fraction(3, 4)
    assert (g_zero_q, g_nonzero_q_third) == (-648, 12)
    ratio = -g_zero_q / (2 * g_nonzero_q_third)
    assert ratio == 27
    f_constant = 24 + 240 + 72
    assert f_constant == 336
    assert f_constant / 2 == 168
    jacobi_constant_total = f_constant + 240 + 6 + 27 * 6
    jacobi_norm_total = 2 * (240 + 6) + Fraction(2, 3) * 27 * 6
    assert Fraction(jacobi_constant_total, 24) == 31
    assert jacobi_norm_total / 20 == 30
    print('E8 projection norm counts:', {str(k): v for k, v in counts.items()})
    print('A2 theta leading terms:', [dict((str(k), v) for k, v in t.items()) for t in theta])
    print('obstruction coefficients:', g_zero_q, g_nonzero_q_third)
    print('required H6/H2 multiplicity ratio:', ratio)
    print('input constant term / Borcherds weight:', f_constant, f_constant // 2)
    print('Jacobi product Weyl coordinates A,C:', 31, 30)
    print('All exact finite checks passed.')


if __name__ == '__main__':
    main()
