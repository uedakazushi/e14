#!/usr/bin/env python3
"""Exact QQ checks for the e14 nullcone lemma (2026-11-27).

Requires Python 3 and SymPy. No input files or random choices.
It constructs all octic diagonal kernels in coefficient degrees 2,...,7,
checks their two chart ideals, and verifies the mixed transvectant normal
forms used in the proof. This is finite exact algebra, not a formal proof.
"""

from functools import lru_cache
from math import factorial
import json
import sympy as sp


@lru_cache(None)
def monomials(i, degree, index_sum):
    if i == 9:
        return ((),) if degree == index_sum == 0 else ()
    return tuple(
        (e,) + rest
        for e in range(degree + 1)
        if index_sum >= i * e
        for rest in monomials(i + 1, degree - e, index_sum - i * e)
    )


def octic_kernels(b):
    result, dimensions = [], []
    for d in range(2, 8):
        src, dst = monomials(0, d, 6 * d), monomials(0, d, 6 * d + 1)
        lookup = {m: i for i, m in enumerate(dst)}
        matrix = sp.zeros(len(dst), len(src))
        for col, mon in enumerate(src):
            for i in range(8):
                if mon[i]:
                    target = list(mon)
                    target[i] -= 1
                    target[i + 1] += 1
                    matrix[lookup[tuple(target)], col] = mon[i] * (i + 1)
        kernel = matrix.nullspace()
        dimensions.append(len(kernel))
        for vector in kernel:
            assert matrix * vector == sp.zeros(len(dst), 1)
            result.append(sp.Add(*(
                coefficient * sp.prod(x ** e for x, e in zip(b, mon))
                for coefficient, mon in zip(vector, src) if coefficient
            )))
    assert dimensions == [1, 2, 4, 6, 11, 16]
    return result, dimensions


def remove_octic_products(b, kernels, dimensions):
    """Keep deterministic complements to products in degrees 2,...,7."""
    generators, degrees, new_counts, offset = [], [], [], 0
    chosen_indices = []
    for d, dimension in zip(range(2, 8), dimensions):
        basis = kernels[offset:offset + dimension]
        offset += dimension

        def products(i, left):
            if i == len(generators):
                return [sp.Integer(1)] if left == 0 else []
            return [generators[i]**e * product
                    for e in range(left // degrees[i] + 1)
                    for product in products(i + 1, left - e*degrees[i])]

        previous_products = products(0, d)
        mons = monomials(0, d, 6*d)

        def vector(p):
            terms = sp.Poly(p, *b, domain=sp.QQ).as_dict()
            return sp.Matrix([terms.get(mon, 0) for mon in mons])

        matrix = sp.Matrix.hstack(*[
            vector(p) for p in previous_products + basis
        ])
        pivots = matrix.rref()[1]
        assert len(pivots) == dimension
        chosen = [i - len(previous_products) for i in pivots
                  if i >= len(previous_products)]
        generators.extend(basis[i] for i in chosen)
        degrees.extend([d] * len(chosen))
        new_counts.append(len(chosen))
        chosen_indices.append(chosen)
    assert new_counts == [1, 2, 3, 4, 4, 4]
    assert chosen_indices == [[0], [0, 1], [1, 2, 3], [1, 2, 4, 5],
                              [3, 7, 8, 9], [2, 10, 11, 12]]
    assert sum(6*d for d in degrees) == 552
    return generators, degrees, new_counts


def transvectant(f, g, r, u, v):
    return sp.expand(sum(
        (-1) ** j * sp.binomial(r, j)
        * sp.diff(f, u, r - j, v, j)
        * sp.diff(g, u, j, v, r - j)
        for j in range(r + 1)
    ))


def main():
    b = sp.symbols('b0:9')
    a = sp.symbols('a0:6')
    u, v, A, B, C, q = sp.symbols('u v A B C q')
    kernels, dimensions = octic_kernels(b)
    octic_generators, octic_degrees, new_counts = remove_octic_products(b, kernels, dimensions)
    first = sp.groebner(
        [p.subs({b[8]: 1, b[7]: 0}) for p in octic_generators], *b[:7],
        order='lex', domain=sp.QQ
    )
    expected = [
        87808*b[0] + b[6]**4,
        52706752*b[1]**2 + 9*b[6]**7,
        134456*b[1]*b[3] - 3*b[6]**6,
        9604*b[1]*b[5] + 3*b[6]**5,
        b[6]**3*(5488*b[1] - 3*b[5]*b[6]**2),
        784*b[2] - 5*b[6]**3,
        343*b[3]**2 + b[6]**5,
        49*b[3]*b[5] - 2*b[6]**4,
        b[6]**3*(14*b[3] + b[5]*b[6]),
        56*b[4] + 15*b[6]**2,
        7*b[5]**2 + 4*b[6]**3,
    ]
    assert [p.as_expr() for p in first.polys] == [
        sp.Poly(p, *b[:7], domain=sp.QQ).monic().as_expr() for p in expected
    ]
    parameterization = dict(zip(b[:7], [
        -7*q**8, 48*q**7, -140*q**6, 224*q**5, -210*q**4,
        112*q**3, -28*q**2
    ]))
    assert all(sp.expand(p.subs(parameterization)) == 0 for p in expected)
    second = sp.groebner(
        [p.subs({b[8]: 0, b[7]: 1, b[6]: 0}) for p in octic_generators], *b[:6],
        order='lex', domain=sp.QQ
    )
    assert [p.as_expr() for p in second.polys] == list(b[:6])
    third = kernels[0].subs({b[8]: 0, b[7]: 0})
    assert sp.Poly(third, b[6]).degree() == 2 and third != 0
    assert sp.expand(kernels[0] - (56*b[4]*b[8]-35*b[5]*b[7]+15*b[6]**2)/56) == 0

    # Four quintic equations a5^(r-1) * coefficient_(5-r)(f(x-p)).
    p = a[4] / (5*a[5])
    quintic = []
    for r in range(2, 6):
        equation = sp.cancel(a[5]**(r-1) * sum(
            sp.binomial(i, 5-r)*a[i]*(-p)**(i-5+r) for i in range(5-r, 6)
        ))
        equation = sp.Poly(equation, *a, domain=sp.QQ).as_expr()
        assert sp.expand(sum((i+1)*a[i+1]*sp.diff(equation, a[i]) for i in range(5))) == 0
        quintic.append(equation)
    assert quintic[0].subs(a[5], 0) == -sp.Rational(2, 5)*a[4]**2

    source = lambda p: sp.expand(p.subs({u: 1, v: 0}))
    g = sum(b[i]*u**i*v**(8-i) for i in range(9))
    for n in range(1, 7):
        obtained = source(transvectant(A**n*u**(5*n), g, n+2, u, v))
        constant = factorial(5*n)//factorial(4*n-2)*factorial(n+2)
        assert obtained == constant*A**n*b[6-n]

    f = sum(a[i]*u**i*v**(5-i) for i in range(4))
    pure = B*u**8
    tests = [
        (f, pure**2, 5, a[0]*B**2),
        (f**2, pure**3, 8, (a[1]**2+2*a[0]*a[2])*B**3),
        (f, pure, 3, a[2]*B),
        (f**2, pure, 4, a[3]**2*B),
    ]
    for left, right, r, target in tests:
        ratio = sp.cancel(source(transvectant(left, right, r, u, v))/target)
        assert ratio.is_Rational and ratio != 0

    special = B*u**8 + C*u**7*v
    hessian = transvectant(special, special, 2, u, v)
    assert hessian == -98*C**2*u**12
    tests = [
        (f, hessian**2, 5, {}, a[0]*C**4),
        (f, special*hessian, 5, {a[0]: 0}, a[1]*C**3),
        (f, hessian, 3, {}, a[2]*C**2),
        (f, special, 3, {a[2]: 0}, a[3]*C),
    ]
    for left, right, r, substitution, target in tests:
        value = source(transvectant(left, right, r, u, v)).subs(substitution)
        ratio = sp.cancel(value/target)
        assert ratio.is_Rational and ratio != 0
    weights = ([8, 12, 16, 20] + [6*d for d in octic_degrees]
               + [4*n+6 for n in range(1, 7)] + [16, 26, 28, 22, 16])
    assert len(weights) == 33 and sum(weights) == 836
    codimension = len(weights) - 13
    last_shift_bound = sum(weights) - 156
    module_bound = last_shift_bound - min(weights)*codimension
    linear_relation_bound = last_shift_bound - min(weights)*(codimension-1)
    assert codimension == 20 and last_shift_bound == 680
    assert min(weights) == 8 and module_bound == 520 and linear_relation_bound == 528
    print(json.dumps({
        'status': 'PASS', 'coefficient_field': 'QQ',
        'octic_kernel_dimensions_d2_to_d7': dimensions,
        'octic_new_counts_d2_to_d7': new_counts,
        'octic_equation_count': len(octic_generators),
        'first_chart_groebner_basis_size': len(first.polys),
        'second_chart_ideal': '(b0,b1,b2,b3,b4,b5)',
        'mixed_transvectant_normal_forms': 'PASS',
        'nullcone_equation_max_automorphic_weight': 42,
        'nullcone_equation_max_standard_degree': 35,
        'nullcone_equation_count': len(weights),
        'nullcone_equation_weight_sum': sum(weights),
        'resolution_codimension': codimension,
        'resolution_last_shift_bound': last_shift_bound,
        'even_ring_generation_bound': module_bound,
        'even_ring_module_relation_bound': linear_relation_bound,
        'even_ring_algebra_relation_bound': 2*module_bound,
    }, indent=2))


if __name__ == '__main__':
    main()
