#!/usr/bin/env python3
"""Exact checks for the E7 to E8 restriction and its 22/121 presentation.

The all-weight lifting and polynomial-ring identification are proved in the
manuscript.  This script checks the explicit slice generators, compares the
character formula in every bidegree through a stated bound, and verifies all
121 toric relations and their minimal two-factorization fibers exactly.
"""
from collections import Counter
from functools import lru_cache
import json
import sympy as sp


@lru_cache(None)
def symmetric_character(n, degree):
    if degree < 0:
        return {}
    dp = [Counter() for _ in range(degree + 1)]
    dp[0][0] = 1
    for w in range(-n, n + 1, 2):
        for d in range(1, degree + 1):
            for h, multiplicity in tuple(dp[d - 1].items()):
                dp[d][h + w] += multiplicity
    return dict(dp[degree])


@lru_cache(None)
def highest_multiplicity(n, a, b, highest):
    if min(a, b, highest) < 0:
        return 0
    result = Counter()
    for h, c in symmetric_character(n, a).items():
        for k, d in symmetric_character(7, b).items():
            result[h + k] += c * d
    return result[highest] - result[highest + 2]


def main():
    a = sp.symbols('a0:5')
    b = sp.symbols('b0:8')
    x = sp.Symbol('x')
    variables = a + b
    hodge = (4,) * 5 + (6,) * 8
    ell = tuple(range(-4, 1)) + tuple(range(-6, 2))
    shift = b[6] / (7 * b[7])
    f = sum(a[i] * x**i for i in range(5))
    g = sum(b[i] * x**i for i in range(8))
    fhat = sp.Poly(sp.expand(f.subs(x, x - shift)), x)
    ghat = sp.Poly(sp.expand(g.subs(x, x - shift)), x)
    aa = [sp.Poly(sp.expand(b[7]**(4-i) * fhat.nth(i)), *variables, domain=sp.QQ)
          for i in range(5)]
    bb = [sp.Poly(sp.expand(b[7]**(6-j) * ghat.nth(j)), *variables, domain=sp.QQ)
          for j in range(6)]

    def derivation(p):
        return sp.expand(sum((i+1)*a[i+1]*sp.diff(p, a[i]) for i in range(4))
                         + sum((j+1)*b[j+1]*sp.diff(p, b[j]) for j in range(7)))

    expected_weights = [28-6*i for i in range(5)] + [42-6*j for j in range(6)]
    for p, expected in zip(aa + bb, expected_weights):
        assert derivation(p.as_expr()) == 0
        for exponents, coefficient in p.terms():
            assert sum(e*w for e, w in zip(exponents, hodge)) == expected
            assert sum(e*w for e, w in zip(exponents, ell)) == 0
    slice_values = [p.as_expr().subs({b[6]: 0, b[7]: 1}, simultaneous=True)
                    for p in aa + bb]
    assert slice_values == list(a) + list(b[:6])
    assert ghat.nth(6) == 0

    bound = 100
    free_weights = sorted(expected_weights)
    free_hilbert = [0] * (bound + 1)
    free_hilbert[0] = 1
    for weight in free_weights:
        for k in range(weight, bound + 1):
            free_hilbert[k] += free_hilbert[k-weight]
    exceptions = []
    blocks = 0
    for k in range(0, bound + 1, 2):
        total_e8 = 0
        for db in range(k//6 + 1):
            if (k - 6*db) % 4:
                continue
            da = (k-6*db)//4
            e7 = highest_multiplicity(5, da, db, 3*da+5*db)
            kernel = highest_multiplicity(5, da-1, db, 3*da+5*db-5)
            e8 = highest_multiplicity(4, da, db, 4*da+5*db)
            defect = e8 - (e7-kernel)
            assert defect == int((da, db) == (1, 0)), (k, da, db, defect)
            if defect:
                exceptions.append({'weight': k, 'bidegree': [da, db], 'dimension': defect})
            total_e8 += e8
            blocks += 1
        assert total_e8 == free_hilbert[k]

    # S = C[A=u^2, B=u^3, X_i=x_i, Y_i=u*x_i], with ten x_i.
    xweights = [10, 12, 16, 18, 22, 24, 28, 30, 36, 42]
    m = len(xweights)
    names = ['A', 'B'] + [f'X{i}' for i in range(1, m+1)] + [f'Y{i}' for i in range(1, m+1)]
    weights = [8, 12] + xweights + [w+4 for w in xweights]
    degrees = [(2,) + (0,)*m, (3,) + (0,)*m]
    degrees += [(0,) + tuple(int(i==j) for j in range(m)) for i in range(m)]
    degrees += [(1,) + tuple(int(i==j) for j in range(m)) for i in range(m)]

    def image(mon):
        return tuple(sum(degrees[i][j] for i in mon) for j in range(m+1))

    @lru_cache(None)
    def factorizations(target, start=0):
        if not any(target):
            return ((),)
        out = []
        for i in range(start, len(degrees)):
            residual = tuple(x-y for x, y in zip(target, degrees[i]))
            if min(residual) < 0:
                continue
            out.extend((i,) + tail for tail in factorizations(residual, i))
        return tuple(out)

    relations = [((1, 1), (0, 0, 0))]
    for i in range(m):
        xi, yi = 2+i, 2+m+i
        relations += [((0, yi), (1, xi)), ((1, yi), (0, 0, xi))]
    for i in range(m):
        for j in range(i, m):
            relations.append(((2+m+i, 2+m+j), (0, 2+i, 2+j)))
    for i in range(m):
        for j in range(i+1, m):
            relations.append(((2+i, 2+m+j), (2+j, 2+m+i)))
    assert len(relations) == 121
    seen = set()
    relation_weights = Counter()
    for left, right in relations:
        left, right = tuple(sorted(left)), tuple(sorted(right))
        degree = image(left)
        assert degree == image(right)
        assert degree not in seen
        seen.add(degree)
        fiber = factorizations(degree)
        assert set(fiber) == {left, right}
        assert not (set(left) & set(right))
        weight = sum(weights[i] for i in left)
        assert weight == sum(weights[i] for i in right)
        relation_weights[weight] += 1
    for i, degree in enumerate(degrees):
        assert factorizations(degree) == ((i,),)
    assert min(relation_weights) == 22 and max(relation_weights) == 92

    print(json.dumps({
        'status': 'PASS',
        'E8_polynomial_generators': len(aa + bb),
        'E8_generator_weights': free_weights,
        'character_comparison_through_weight': bound,
        'bidegrees_checked': blocks,
        'restriction_cokernel': exceptions,
        'image_minimal_generators': len(names),
        'image_generator_weight_distribution': dict(sorted(Counter(weights).items())),
        'image_minimal_binomial_relations': len(relations),
        'image_relation_weight_distribution': dict(sorted(relation_weights.items())),
        'max_image_relation_weight': max(relation_weights),
        'two_factorization_fibers_checked': len(seen),
        'scope': 'Exact finite checks; global generation and the all-weight cokernel statement are proved in the manuscript.'
    }, indent=2))


if __name__ == '__main__':
    main()
