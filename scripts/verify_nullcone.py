#!/usr/bin/env python3
"""Exact QQ checks for the e14 nullcone lemma (2026-11-27).

Requires Python 3 and SymPy. No input files or random choices.
It constructs all octic diagonal kernels in coefficient degrees 2,...,7,
selects eight equations, certifies both chart radicals, and verifies the mixed transvectant normal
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


def verify_regular_five(a, b, q2, q3, g12, j10, u, v):
    """Exact identities underlying the five-element regular-sequence proof.

    Only polynomial identities, ranks, and normal forms are asserted here.
    Height five and descent to A are proved in the manuscript.
    Uses this module's sympy alias sp and transvectant().
    """
    f = sum(a[i]*u**i*v**(5-i) for i in range(6))
    g = sum(b[i]*u**i*v**(8-i) for i in range(9))
    j14 = sp.expand(transvectant(f**2, g, 4, u, v).subs({u:1, v:0}))
    expected = (
        120960*a[5]**2*b[4]-120960*a[5]*a[4]*b[5]
        +40320*(2*a[5]*a[3]+a[4]**2)*b[6]
        -35280*(2*a[5]*a[2]+2*a[4]*a[3])*b[7]
        +40320*(2*a[5]*a[1]+2*a[4]*a[2]+a[3]**2)*b[8]
    )
    assert sp.expand(j14-expected) == 0
    assert sp.expand(q2-(a[5]*a[3]-sp.Rational(2,5)*a[4]**2)) == 0
    assert sp.expand(q3-(a[5]**2*a[2]-sp.Rational(3,5)*a[5]*a[4]*a[3]
                         +sp.Rational(4,25)*a[4]**3)) == 0
    assert sp.expand(g12-(56*b[4]*b[8]-35*b[5]*b[7]+15*b[6]**2)/56) == 0
    assert sp.expand(j10-36*(10*a[5]*b[5]-12*a[4]*b[6]
                             +21*a[3]*b[7]-56*a[2]*b[8])) == 0
    equations = [q2,j10,q3,g12,j14]
    weights = [8,10,12,12,14]
    ks = [4]*6+[6]*9
    ells = [i-4 for i in range(6)]+[j-6 for j in range(9)]
    for p, weight in zip(equations, weights):
        derivative = sum((i+1)*a[i+1]*sp.diff(p,a[i]) for i in range(5))
        derivative += sum((j+1)*b[j+1]*sp.diff(p,b[j]) for j in range(8))
        assert sp.expand(derivative) == 0
        for mon in sp.Poly(p,*a,*b,domain=sp.QQ).as_dict():
            assert sum(e*k for e,k in zip(mon,ks)) == weight
            assert sum(e*ell for e,ell in zip(mon,ells)) == 0
    assert (sp.hessian(q2,(a[3],a[4],a[5]))/2).rank() == 3
    point = {a[i]:0 for i in range(6)}
    point.update({a[5]:1,a[2]:1})
    assert q2.subs(point) == 0 and q3.subs(point) == 1
    assert (sp.hessian(g12,b)/2).rank() == 5
    matrix = sp.Matrix([[sp.diff(p,x) for x in b] for p in (j10,j14)])
    assert sp.expand(matrix[:,[4,5]].det()+43545600*a[5]**3) == 0
    boundary = matrix.subs({a[5]:0,a[4]:0})
    assert sp.expand(boundary[:,[7,8]].det()-30481920*a[3]**3) == 0
    rank_one = boundary.subs(a[3],0)
    assert rank_one == sp.Matrix([[0]*8+[-2016*a[2]],[0]*9])
    assert rank_one.subs(a[2],0) == sp.zeros(2,9)
    linear_nullcone = {a[5]:0,a[4]:0,b[8]:0,b[7]:0,b[6]:0}
    assert all(sp.expand(p.subs(linear_nullcone)) == 0 for p in equations)
    return {'regular_sequence_weights':weights,
            'five_regular_sequence_source_checks':'PASS',
            'octic_quadric_rank':5,
            'linear_rank_strata_normal_forms':'PASS',
            'linear_nullcone_subspace_dimension':10}


def main():
    b = sp.symbols('b0:9')
    a = sp.symbols('a0:6')
    u, v, A, B, C, q = sp.symbols('u v A B C q')
    kernels, dimensions = octic_kernels(b)
    octic_generators, octic_degrees, new_counts = remove_octic_products(b, kernels, dimensions)
    full_octic_generators = octic_generators
    selected_indices = [0, 2, 5, 6, 8, 13, 16, 17]
    selected_kernel_labels = [(2, 0), (3, 1), (4, 3), (5, 1),
                              (5, 4), (6, 9), (7, 11), (7, 12)]
    octic_generators = [full_octic_generators[i] for i in selected_indices]
    octic_degrees = [octic_degrees[i] for i in selected_indices]
    assert octic_degrees == [2, 3, 4, 5, 5, 6, 7, 7]
    assert sum(6*d for d in octic_degrees) == 234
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
    # Exact power-membership certificates. They imply that every common
    # zero of the selected equations satisfies all reference equations.
    # No radical computation or probabilistic rank test is assumed.
    first_chart_powers = [3, 2, 2, 2, 2, 4, 2, 3, 2, 1, 4]
    for polynomial, exponent in zip(expected, first_chart_powers):
        assert first.reduce(sp.expand(polynomial**exponent))[1] == 0
    assert len(first.polys) == 15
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

    # Every smaller-weight even invariant vanishes at f=0, g=x^8+x:
    # a surviving diagonal monomial has 2*e8=5*e1, hence degree >=7.
    weight42_point = {x: 0 for x in b}
    weight42_point.update({b[1]: 1, b[8]: 1})
    offset7 = sum(dimensions[:-1])
    assert all(p.subs(weight42_point) == 0 for p in kernels[:offset7])
    assert kernels[offset7+11].subs(weight42_point) == 1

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
    full_f = sum(a[i]*u**i*v**(5-i) for i in range(6))
    global_q2 = transvectant(full_f, full_f, 2, u, v)/80
    assert sp.expand(source(global_q2)-quintic[0]) == 0
    assert sp.expand(global_q2.subs({u:0,v:1})-(a[0]*a[2]-sp.Rational(2,5)*a[1]**2)) == 0
    quadric_matrix = sp.hessian(quintic[0], (a[3],a[4],a[5]))/2
    assert quadric_matrix.det() != 0  # rank 3, hence geometrically irreducible
    global_f10 = transvectant(full_f, g, 3, u, v)
    f10_source = 36*(10*a[5]*b[5]-12*a[4]*b[6]+21*a[3]*b[7]-56*a[2]*b[8])
    assert sp.expand(source(global_f10)-f10_source) == 0
    regular_pair_point = {x:0 for x in list(a)+list(b)}
    regular_pair_point.update({a[5]:1,b[5]:1})
    assert quintic[0].subs(regular_pair_point) == 0
    assert f10_source.subs(regular_pair_point) == 360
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
    # Each of the mixed n=1,...,6 equations is necessary among this family.
    # For n0, take w=(1,0), f=u^5, g=u^(6-n0)v^(n0+2).
    # This point is outside the nullcone but kills all other 22 equations.
    # The finite-sevenfold-root octic case alone would miss these points.
    for n0 in range(1, 7):
        degree = 6-n0
        counter_f, counter_g = u**5, u**degree*v**(8-degree)
        counter_h = transvectant(counter_g, counter_g, 2, u, v)
        counter_mixed = [source(transvectant(counter_f**n, counter_g, n+2, u, v))
                         for n in range(1, 7)]
        assert [i+1 for i,x in enumerate(counter_mixed) if x] == [n0]
        for left,right,order in [(counter_f,counter_g**2,5),
                                 (counter_f**2,counter_g**3,8),
                                 (counter_f,counter_h**2,5),
                                 (counter_f,counter_g*counter_h,5),
                                 (counter_f,counter_h,3)]:
            assert source(transvectant(left,right,order,u,v)) == 0
        counter_a = {a[i]: int(i == 5) for i in range(6)}
        counter_b = {b[i]: int(i == degree) for i in range(9)}
        assert all(e.subs(counter_a) == 0 for e in quintic)
        assert all(e.subs(counter_b) == 0 for e in octic_generators)
    weights = ([8, 12, 16, 20] + [6*d for d in octic_degrees]
               + [4*n+6 for n in range(1, 7)] + [16, 26, 28, 22, 16])
    assert len(weights) == 23 and sum(weights) == 518
    codimension = len(weights) - 13
    last_shift_bound = sum(weights) - 156
    sorted_weights = sorted(weights)
    regular_five = verify_regular_five(
        a, b, quintic[0], quintic[1], kernels[0], f10_source, u, v)
    # The manuscript proves the five-element regular sequence by CM descent.
    # Quotienting the polynomial resolution preserves all minimal shifts.
    remaining_weights = sorted_weights.copy()
    for weight in regular_five['regular_sequence_weights']:
        remaining_weights.remove(weight)
    assert len(remaining_weights) == 18 and sum(remaining_weights) == 462
    assert (sum(remaining_weights) + (-156+sum(regular_five['regular_sequence_weights']))) == last_shift_bound
    sigma_c = sum(remaining_weights[:codimension])
    sigma_c_minus_one = sum(remaining_weights[:codimension-1])
    module_bound = last_shift_bound - sigma_c
    linear_relation_bound = last_shift_bound - sigma_c_minus_one
    assert codimension == 10 and last_shift_bound == 362
    assert sigma_c == 198 and sigma_c_minus_one == 172
    assert min(weights) == 8 and module_bound == 164 and linear_relation_bound == 190
    print(json.dumps({
        'status': 'PASS', 'coefficient_field': 'QQ',
        'octic_kernel_dimensions_d2_to_d7': dimensions,
        'octic_new_counts_d2_to_d7': new_counts,
        'octic_selected_kernel_labels': selected_kernel_labels,
        'octic_selected_original_indices': selected_indices,
        'octic_equation_count': len(octic_generators),
        'octic_equation_weight_sum': sum(6*d for d in octic_degrees),
        'first_chart_radical_certificate_powers': first_chart_powers,
        'first_chart_groebner_basis_size': len(first.polys),
        'second_chart_ideal': '(b0,b1,b2,b3,b4,b5)',
        'mixed_transvectant_normal_forms': 'PASS',
        'weight42_necessary_even_generator': 'K_(7,11)(x^8+x)=1',
        'mixed_n1_to_n6_omission_counterexamples': 'PASS',
        'nullcone_equation_max_automorphic_weight': 42,
        'nullcone_equation_max_standard_degree': 35,
        'nullcone_equation_count': len(weights),
        'nullcone_equation_weight_sum': sum(weights),
        'resolution_codimension': codimension,
        'resolution_last_shift_bound': last_shift_bound,
        'nullcone_sorted_weights': sorted_weights,
        **regular_five,
        'quotient_polynomial_weights': remaining_weights,
        'quotient_polynomial_weight_sum': sum(remaining_weights),
        'quotient_a_invariant': -100,
        'koszul_sigma_c': sigma_c,
        'koszul_sigma_c_minus_one': sigma_c_minus_one,
        'even_ring_generation_bound': module_bound,
        'even_ring_module_relation_bound': linear_relation_bound,
        'even_ring_algebra_relation_bound': 2*module_bound,
    }, indent=2))


if __name__ == '__main__':
    main()
