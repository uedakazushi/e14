#!/usr/bin/env python3
"""Exact bounded quotients of the even ring by the nullcone equations.

The invariant certificate is made by compute_invariants.py.  We check its
derivatives and gradings, independently recover the Hilbert dimensions on
the T chart, and compute (A / (f_1,...,f_r)A)_k over QQ.  Representatives are
monomials in the named generators of the input certificate.  This computes
minimal module generators only in the stated range; it does not assert
that their list is complete.  No modular ranks or random choices are used.
"""

import argparse
import json
from collections import Counter
from functools import lru_cache
from math import factorial, gcd, lcm
from pathlib import Path

import sympy as sp

from compute_boundary_module import W, ZERO, as_t, derivative, hilbert, mul, pivots
from verify_nullcone import octic_kernels, transvectant


def block_pivots(columns):
    """Exact column pivots, split by the preserved quintic coefficient degree."""
    positions = [W.index(16-3*i) for i in range(6)]
    blocks = {}
    for index, polynomial in enumerate(columns):
        if not polynomial:
            continue
        degrees = {sum(mon[i] for i in positions) for mon in polynomial}
        assert len(degrees) == 1, 'inhomogeneous quintic coefficient degree'
        degree = degrees.pop()
        blocks.setdefault(degree, []).append((index, polynomial))
    result = []
    for block in blocks.values():
        polynomials = [p for _, p in block]
        monomials = sorted(set().union(*(p.keys() for p in polynomials)))
        result.extend(block[j][0] for j in pivots(polynomials, monomials))
    return tuple(sorted(result))


SOURCE_WEIGHTS = [4]*6+[6]*8+[3]
SOURCE_ELL = [i-4 for i in range(6)]+[j-6 for j in range(8)]+[1]


@lru_cache(None)
def source_monomials(weight, ell=0, position=0):
    if position == len(SOURCE_WEIGHTS):
        return ((),) if weight == ell == 0 else ()
    return tuple((e,)+m for e in range(weight//SOURCE_WEIGHTS[position]+1)
                 for m in source_monomials(weight-e*SOURCE_WEIGHTS[position],
                                            ell-e*SOURCE_ELL[position], position+1))


def kernel_generators(weight, degrees=None):
    """An exact D-kernel basis, calculated in quintic-degree blocks."""
    source, target = source_monomials(weight), source_monomials(weight, 1)
    result = []
    for degree in sorted({sum(mon[:6]) for mon in source}):
        if degrees is not None and degree not in degrees:
            continue
        src = [mon for mon in source if sum(mon[:6]) == degree]
        dst = [mon for mon in target if sum(mon[:6]) == degree]
        lookup = {mon: j for j, mon in enumerate(dst)}
        data = {}
        for j, mon in enumerate(src):
            for m, coefficient in derivative(mon).items():
                data[lookup[m], j] = coefficient
        matrix = sp.Matrix(len(dst), len(src), lambda i, j: data.get((i, j), 0))
        kernel = matrix.nullspace()
        print({'phase': 'kernel', 'weight': weight, 'quintic_degree': degree,
               'source': len(src), 'dimension': len(kernel)}, flush=True)
        for vector in kernel:
            denominator = lcm(*(int(x.q) for x in vector))
            integers = [int(x*denominator) for x in vector]
            divisor = gcd(*integers)
            integers = [x//divisor for x in integers]
            if next(x for x in integers if x) < 0:
                integers = [-x for x in integers]
            assert matrix*sp.Matrix(integers) == sp.zeros(len(dst), 1)
            terms = [(c, list(mon)) for c, mon in zip(integers, src) if c]
            result.append((terms, as_t(terms)))
    return result


def kernel_completion(weight, columns, old_pivots, expected_dimension):
    """Complete only deficient blocks; never reduce a full block a second time.

    If sum(dim source - dim target) is the known Hilbert dimension, every
    D block is surjective.  Thus its kernel dimension is known before its
    nullspace is calculated.  Otherwise we calculate all kernel blocks.
    All ranks and complements are over QQ.
    """
    positions = [W.index(16-3*i) for i in range(6)]
    degree = lambda p: sum(next(iter(p))[i] for i in positions)
    old_dimensions = Counter(degree(columns[j]) for j in old_pivots)
    src = Counter(sum(mon[:6]) for mon in source_monomials(weight))
    dst = Counter(sum(mon[:6]) for mon in source_monomials(weight, 1))
    dimensions = {d: src[d]-dst[d] for d in sorted(src.keys() | dst.keys())}
    full_kernel = None
    if sum(dimensions.values()) != expected_dimension:
        full_kernel = kernel_generators(weight)
        dimensions = Counter(sum(terms[0][1][:6]) for terms, _ in full_kernel)
    assert sum(dimensions.values()) == expected_dimension
    assert all(0 <= old_dimensions[d] <= dimension for d, dimension in dimensions.items())
    needed = {d for d, dimension in dimensions.items() if old_dimensions[d] < dimension}
    kernel = (kernel_generators(weight, needed) if full_kernel is None else
              [(terms, p) for terms, p in full_kernel if sum(terms[0][1][:6]) in needed])
    assert len(kernel) == sum(dimensions[d] for d in needed)
    old_basis = [columns[j] for j in old_pivots if degree(columns[j]) in needed]
    complement = block_pivots(old_basis+[p for _, p in kernel])
    assert len(complement) == sum(dimensions[d] for d in needed)
    selected = [kernel[j-len(old_basis)] for j in complement if j >= len(old_basis)]
    assert len(old_pivots)+len(selected) == expected_dimension
    metadata = {'kernel_block_dimensions': dict(dimensions),
                'old_product_block_ranks': dict(old_dimensions),
                'computed_kernel_blocks': sorted(needed)}
    print({'phase': 'kernel_completion', 'weight': weight,
           'new_generators': len(selected), **metadata}, flush=True)
    return selected, metadata


def falling(n, r):
    return factorial(n) // factorial(n-r) if 0 <= r <= n else 0


def binary_power(coefficients, exponent, limit):
    """Coefficients in increasing powers of v, truncated after v**limit."""
    result = [sp.Integer(1)]
    for _ in range(exponent):
        product = [sp.Integer(0)] * min(limit+1, len(result)+len(coefficients)-1)
        for i, a in enumerate(result):
            for j, b in enumerate(coefficients[:len(product)-i]):
                product[i+j] += a*b
        result = [sp.expand(x) for x in product]
    return result


def binary_product(left, right, limit):
    """Product coefficients in increasing powers of v, truncated."""
    return [sp.expand(sum(left[j]*right[i-j]
                         for j in range(max(0, i-len(right)+1), min(i, len(left)-1)+1)))
            for i in range(min(limit+1, len(left)+len(right)-1))]


def source_transvectant(left, left_degree, right, right_degree, order):
    """Unnormalised transvectant evaluated at (u,v)=(1,0)."""
    return sp.expand(factorial(order) * sum(
        (-1)**j * falling(left_degree-j, order-j)
        * falling(right_degree-order+j, j) * left[j] * right[order-j]
        for j in range(order+1)
        if j < len(left) and order-j < len(right)
    ))


def weight42_covariants():
    """Four octic source kernels and the source of (f**3,g**5)_13 on T."""
    t = sp.symbols(' '.join('t'+str(w) for w in W))
    f = [t[W.index(1+3*j)] for j in range(6)]
    g = [sp.Integer(1), sp.Integer(0)]+[t[W.index(3*j)] for j in range(2, 9)]
    mixed = source_transvectant(binary_power(f, 3, 13), 15,
                               binary_power(g, 5, 13), 40, 13)
    result = {'(f^3,g^5)_13': sp.Poly(mixed, *t, domain=sp.QQ).as_dict()}
    b = sp.symbols('b0:9')
    kernels, _ = octic_kernels(b)
    substitution = {b[j]: t[W.index(24-3*j)] for j in range(7)}
    substitution.update({b[7]: 0, b[8]: 1})
    for j in (2, 10, 11, 12):
        result['K_7_'+str(j)] = sp.Poly(kernels[-16+j].subs(substitution),
                                      *t, domain=sp.QQ).as_dict()
    assert all(sum(e*w for e, w in zip(mon, W)) == 42
               for polynomial in result.values() for mon in polynomial)
    return result


def weight41_covariant():
    """T restriction of c times the source of (f**2,g*(g,g)_2**2)_9."""
    t = sp.symbols(' '.join('t'+str(w) for w in W))
    f = [t[W.index(1+3*j)] for j in range(6)]
    g = [sp.Integer(1), sp.Integer(0)]+[t[W.index(3*j)] for j in range(2, 9)]
    u, v = sp.symbols('u v')
    binary_g = sum(g[i]*u**(8-i)*v**i for i in range(9))
    h = sp.Poly(transvectant(binary_g, binary_g, 2, u, v), u, v)
    hcoeff = [h.coeff_monomial(u**(12-i)*v**i) for i in range(13)]
    h2 = binary_power(hcoeff, 2, 9)
    gh2 = [sp.expand(sum(g[j]*h2[i-j] for j in range(min(i, 8)+1)))
           for i in range(10)]
    expression = source_transvectant(binary_power(f, 2, 9), 10, gh2, 32, 9)
    polynomial = sp.Poly(expression, *t, domain=sp.QQ).as_dict()
    assert all(sum(e*w for e, w in zip(mon, W)) == 41 for mon in polynomial)
    return polynomial


def weight43_44_covariants():
    """Sources of c(f,h*t**2)_4, c(f,h**2*u)_4, and (f**2,h**3)_8.

    Here h=(g,g)_2, t=(g,g)_4, and u=(g,g)_6.  On the T chart c=1.
    """
    variables = sp.symbols(' '.join('t'+str(w) for w in W))
    f = [variables[W.index(1+3*j)] for j in range(6)]
    g = [sp.Integer(1), sp.Integer(0)]+[variables[W.index(3*j)] for j in range(2, 9)]
    x, y = sp.symbols('u v')
    binary_g = sum(g[i]*x**(8-i)*y**i for i in range(9))

    def quadratic(order):
        p = sp.Poly(transvectant(binary_g, binary_g, order, x, y), x, y)
        degree = 16-2*order
        return [p.coeff_monomial(x**(degree-i)*y**i) for i in range(degree+1)]

    h, t, u = (quadratic(order) for order in (2, 4, 6))
    expressions = [
        (43, 'c*(f,h*t^2)_4', source_transvectant(
            f, 5, binary_product(h, binary_power(t, 2, 4), 4), 28, 4)),
        (43, 'c*(f,h^2*u)_4', source_transvectant(
            f, 5, binary_product(binary_power(h, 2, 4), u, 4), 28, 4)),
        (44, '(f^2,h^3)_8', source_transvectant(
            binary_power(f, 2, 8), 10, binary_power(h, 3, 8), 36, 8)),
    ]
    result = {}
    for weight, name, expression in expressions:
        polynomial = sp.Poly(expression, *variables, domain=sp.QQ).as_dict()
        assert polynomial and all(sum(e*w for e, w in zip(mon, W)) == weight
                                  for mon in polynomial)
        result.setdefault(weight, []).append((name, polynomial))
    return result


def nullcone_equations():
    """The 23 current nullcone equations, with the paper's kernel labels."""
    a, b = sp.symbols('a0:6'), sp.symbols('b0:9')
    t = sp.symbols(' '.join('t'+str(w) for w in W))
    substitution = {a[i]: t[W.index(16-3*i)] for i in range(6)}
    substitution.update({b[j]: t[W.index(24-3*j)] for j in range(7)})
    substitution.update({b[7]: 0, b[8]: 1})
    result = []

    def append(name, weight, expression):
        expression = sp.Poly(expression.subs(substitution), *t, domain=sp.QQ)
        terms = expression.as_dict()
        assert terms and all(sum(e*w for e, w in zip(mon, W)) == weight
                             for mon in terms), name
        result.append({'name': name, 'weight': weight, 'poly': terms})

    shift = a[4]/(5*a[5])
    for r in range(2, 6):
        equation = sp.cancel(a[5]**(r-1) * sum(
            sp.binomial(i, 5-r)*a[i]*(-shift)**(i-5+r)
            for i in range(5-r, 6)
        ))
        append('Q'+str(r), 4*r, equation)
    kernels, dimensions = octic_kernels(b)
    selected_octic = {2: [0], 3: [1], 4: [3], 5: [1, 4], 6: [9], 7: [11, 12]}
    offset = 0
    for d, dimension in zip(range(2, 8), dimensions):
        for index in selected_octic[d]:
            append('K_'+str(d)+'_'+str(index), 6*d, kernels[offset+index])
        offset += dimension

    fcoeff, gcoeff = list(reversed(a)), list(reversed(b))
    for n in range(1, 7):
        equation = source_transvectant(binary_power(fcoeff, n, n+2), 5*n,
                                      gcoeff, 8, n+2)
        append('M'+str(n), 4*n+6, equation)
    u, v = sp.symbols('u v')
    g = sum(b[i]*u**i*v**(8-i) for i in range(9))
    h = sp.Poly(transvectant(g, g, 2, u, v), u, v)
    hcoeff = [h.coeff_monomial(u**(12-i)*v**i) for i in range(13)]
    ghcoeff = [sp.expand(sum(gcoeff[j]*hcoeff[i-j]
                            for j in range(max(0, i-12), min(8, i)+1)))
               for i in range(6)]
    specifications = [
        ('FG2', 16, fcoeff, 5, binary_power(gcoeff, 2, 5), 16, 5),
        ('F2G3', 26, binary_power(fcoeff, 2, 8), 10,
         binary_power(gcoeff, 3, 8), 24, 8),
        ('FH2', 28, fcoeff, 5, binary_power(hcoeff, 2, 5), 24, 5),
        ('FGH', 22, fcoeff, 5, ghcoeff, 20, 5),
        ('FH', 16, fcoeff, 5, hcoeff, 12, 3),
    ]
    for name, weight, left, ld, right, rd, order in specifications:
        append(name, weight, source_transvectant(left, ld, right, rd, order))
    assert len(result) == 23 and sum(f['weight'] for f in result) == 518
    return result


def calculate(input_path, bound, extend_kernels=False, extend_odd_kernels=False,
              algebra_indecomposables=False, generators_output=None):
    source = json.loads(input_path.read_text())
    available = max(row['weight'] for row in source['dimensions'])
    assert 0 <= bound <= available+(8 if extend_kernels or extend_odd_kernels else 0)
    generators = []
    for generator in source['generators']:
        if generator['weight'] > bound:
            continue
        dp = {}
        for coefficient, mon in generator['terms']:
            assert sum(e*w for e, w in zip(mon, SOURCE_WEIGHTS)) == generator['weight']
            assert sum(e*w for e, w in zip(mon, SOURCE_ELL)) == 0
            for m, c in derivative(mon).items():
                dp[m] = dp.get(m, 0)+coefficient*c
        assert not any(dp.values()), generator['name']
        polynomial = as_t(generator['terms'])
        assert polynomial and all(sum(e*w for e, w in zip(m, W)) == generator['weight']
                                  for m in polynomial)
        generators.append((generator['name'], generator['weight'], polynomial))

    @lru_cache(None)
    def products(weight, start=0):
        if weight == 0:
            return (((), {ZERO: 1}),)
        result = []
        for j in range(start, len(generators)):
            name, w, polynomial = generators[j]
            if w <= weight:
                result.extend(((name,)+names, mul(polynomial, p))
                              for names, p in products(weight-w, j))
        return tuple(result)

    dimensions, bases, additional, extensions = hilbert(bound), {}, [], []
    additional_odd, odd_extensions = [], []
    extension_bases = {}
    if extend_kernels or extend_odd_kernels or bound >= 42:
        # R has no positive weights below 8.  Thus all factors that enter
        # R-decomposables of weight <= bound lie in weights <= bound-8.
        assert dimensions[1:8] == [0]*7
        checked_odd_bound = min(available, bound) if extend_odd_kernels else bound-8
        for weight in range(1, checked_odd_bound+1, 2):
            rank = len(block_pivots([p for _, p in products(weight)]))
            assert rank == dimensions[weight], ('odd lower-factor mismatch', weight)
    if extend_odd_kernels:
        for weight in range(available+1, bound+1):
            if weight % 2 == 0:
                continue
            candidates = products(weight)
            columns = [p for _, p in candidates]
            old_pivots = block_pivots(columns)
            old_rank = len(old_pivots)
            extension_bases[weight] = [columns[j] for j in old_pivots]
            selected, metadata = kernel_completion(weight, columns, old_pivots,
                                                   dimensions[weight])
            for index, (terms, polynomial) in enumerate(selected, 1):
                name = 'F'+str(weight)+'_'+str(index)
                assert name not in {g[0] for g in generators}
                additional_odd.append({'name': name, 'weight': weight, 'terms': terms})
                generators.append((name, weight, polynomial))
            odd_extensions.append({'weight': weight, 'previous_product_rank': old_rank,
                                   'dimension_R': dimensions[weight],
                                   'new_R_indecomposables': len(selected), **metadata})
            products.cache_clear()
    for weight in range(0, bound+1, 2):
        candidates = products(weight)
        columns = [p for _, p in candidates]
        chosen = block_pivots(columns)
        if len(chosen) < dimensions[weight] and extend_kernels and weight > available:
            old_rank = len(chosen)
            extension_bases[weight] = [columns[j] for j in chosen]
            selected, metadata = kernel_completion(weight, columns, chosen,
                                                   dimensions[weight])
            new_candidates = []
            for index, (terms, polynomial) in enumerate(selected, 1):
                name = 'F'+str(weight)+'_'+str(index)
                assert name not in {g[0] for g in generators}
                additional.append({'name': name, 'weight': weight, 'terms': terms})
                generators.append((name, weight, polynomial))
                new_candidates.append(((name,), polynomial))
            extensions.append({'weight': weight, 'previous_product_rank': old_rank,
                               'dimension_R': dimensions[weight],
                               'new_R_indecomposables': len(selected), **metadata})
            products.cache_clear()
            chosen = chosen+tuple(range(len(candidates), len(candidates)+len(new_candidates)))
            candidates = candidates+tuple(new_candidates)
        assert len(chosen) == dimensions[weight], ('Hilbert mismatch', weight)
        bases[weight] = [candidates[j] for j in chosen]
        print({'phase': 'A_basis', 'weight': weight, 'dimension': len(chosen)}, flush=True)
    if generators_output:
        full_generators = [
            {key: generator[key] for key in ('name', 'weight', 'terms')}
            for generator in source['generators'] if generator['weight'] <= bound
        ]+additional_odd+additional
        full_generators.sort(key=lambda generator: (
            generator['weight'], int(generator['name'].rsplit('_', 1)[1])))
        generators_output.write_text(json.dumps({
            'coefficient_field': 'QQ', 'maximum_weight': bound,
            'variables': source['variables'], 'weights': SOURCE_WEIGHTS,
            'torus_weights': [2*w for w in SOURCE_ELL],
            'dimensions': [{'weight': weight, 'dimension': dimensions[weight]}
                           for weight in range(bound+1)],
            'generators': full_generators,
            'all_R_weights_through_bound_verified': extend_odd_kernels,
            'even_spanning_hilbert_verified': True,
            'relations_computed': False,
        }, indent=2)+'\n')
        print({'phase': 'generator_output', 'path': str(generators_output),
               'generator_count': len(full_generators)}, flush=True)
    equations = nullcone_equations()
    rows = []
    for weight in range(0, bound+1, 2):
        ideal = []
        for f in equations:
            if f['weight'] <= weight:
                ideal.extend(mul(f['poly'], p)
                             for _, p in bases[weight-f['weight']])
        basis = bases[weight]
        columns = ideal+[p for _, p in basis]
        chosen = block_pivots(columns)
        assert len(chosen) == dimensions[weight], ('ideal outside A', weight)
        representatives = [list(basis[j-len(ideal)][0])
                           for j in chosen if j >= len(ideal)]
        row = {'weight': weight, 'dimension_A': dimensions[weight],
               'ideal_rank': len(chosen)-len(representatives),
               'quotient_dimension': len(representatives),
               'representatives': representatives}
        rows.append(row)
        print({'phase': 'nullcone_module', **{k: v for k, v in row.items()
                                           if k != 'representatives'}}, flush=True)
    module = {'equations': [{'name': f['name'], 'weight': f['weight']} for f in equations],
              'module_generators_in_computed_range': sum(r['quotient_dimension'] for r in rows),
              'rows': rows}
    explicit41_check = {}
    if extend_odd_kernels and bound >= 41:
        decomposables_R = [p for names, p in products(41) if len(names) >= 2]
        rank = len(block_pivots(decomposables_R))
        assert dimensions[41]-rank == 1
        assert len(block_pivots(decomposables_R+[weight41_covariant()])) == dimensions[41]
        explicit41_check = {'weight': 41, 'dimension_R': dimensions[41],
                            'rank_R_decomposables': rank,
                            'R_indecomposable_basis': ['c*(f^2,g*(g,g)_2^2)_9']}
    explicit42, explicit_check = {}, {}
    if bound >= 42:
        explicit42 = weight42_covariants()
        decomposables_R = [p for names, p in products(42) if len(names) >= 2]
        rank = len(block_pivots(decomposables_R))
        compact_R = [explicit42[name] for name in
                     ('K_7_2', 'K_7_10', 'K_7_12', '(f^3,g^5)_13')]
        assert len(block_pivots(decomposables_R+compact_R)) == dimensions[42]
        assert dimensions[42]-rank == 4
        explicit_check = {'weight': 42, 'dimension_R': dimensions[42],
                          'rank_R_decomposables': rank,
                          'R_indecomposable_basis': ['K_7_2', 'K_7_10', 'K_7_12',
                                                    '(f^3,g^5)_13'],
                          'A_basis_checked': False}
    explicit43_44_check = {}
    if bound >= 43:
        positions = [W.index(16-3*i) for i in range(6)]
        degree = lambda p: sum(next(iter(p))[i] for i in positions)
        for weight, forms in weight43_44_covariants().items():
            if weight > bound:
                continue
            if weight in extension_bases:
                old_basis = extension_bases[weight]
            else:
                decomposables_R = [p for names, p in products(weight) if len(names) >= 2]
                old_basis = [decomposables_R[j] for j in block_pivots(decomposables_R)]
            affected = {degree(p) for _, p in forms}
            relevant = [p for p in old_basis if degree(p) in affected]
            assert len(old_basis)+len(forms) == dimensions[weight]
            assert len(block_pivots(relevant+[p for _, p in forms])) == len(relevant)+len(forms)
            explicit43_44_check[weight] = {
                'dimension_R': dimensions[weight], 'rank_R_decomposables': len(old_basis),
                'quintic_degrees': sorted(affected), 'affected_block_old_rank': len(relevant),
                'affected_block_new_rank': len(relevant)+len(forms),
                'R_indecomposable_basis': [name for name, _ in forms],
            }
    algebra_rows = []
    if algebra_indecomposables:
        for weight in range(2, bound+1, 2):
            decomposables = []
            for left in range(2, weight//2+1, 2):
                right = weight-left
                for i, (_, p) in enumerate(bases[left]):
                    decomposables.extend(mul(p, q) for _, q in
                                          (bases[right][i:] if left == right else bases[right]))
            basis = bases[weight]
            chosen = block_pivots(decomposables+[p for _, p in basis])
            assert len(chosen) == dimensions[weight]
            representatives = [list(basis[j-len(decomposables)][0])
                               for j in chosen if j >= len(decomposables)]
            row = {'weight': weight, 'dimension_A': dimensions[weight],
                   'indecomposables_A': len(representatives),
                   'representatives': representatives}
            if weight == 42:
                assert len(representatives) == 5
                assert len(block_pivots(decomposables+list(explicit42.values()))) == dimensions[42]
                explicit_check['A_basis_checked'] = True
                explicit_check['A_indecomposable_basis'] = ['K_7_2', 'K_7_10', 'K_7_11',
                                                           'K_7_12', '(f^3,g^5)_13']
            algebra_rows.append(row)
            print({k: v for k, v in row.items() if k != 'representatives'}, flush=True)
    return {'coefficient_field': 'QQ', 'maximum_weight': bound,
            'input_maximum_weight': available,
            'T_weights': W, 'source_derivatives_and_gradings_verified': True,
            'even_spanning_hilbert_verified': True, 'complete_module_generation': False,
            'all_R_weights_through_bound_verified': extend_odd_kernels,
            'additional_even_generators': additional,
            'even_kernel_extensions': extensions,
            'additional_odd_generators': additional_odd,
            'odd_kernel_extensions': odd_extensions,
            'weight41_explicit_covariant': explicit41_check,
            'weight42_explicit_covariants': explicit_check,
            'weight43_44_explicit_covariants': explicit43_44_check,
            'algebra_indecomposable_rows': algebra_rows,
            'nullcone_module': module}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--invariants', required=True, type=Path)
    parser.add_argument('--max-weight', type=int, default=40)
    parser.add_argument('--extend-even-kernels', action='store_true',
                        help='Complete missing even kernels, at most 8 weights beyond the input.')
    parser.add_argument('--extend-odd-kernels', action='store_true',
                        help='Also complete missing odd kernels and verify all R weights.')
    parser.add_argument('--algebra-indecomposables', action='store_true')
    parser.add_argument('--generators-output', type=Path,
                        help='Write verified coefficient generators before the module computations.')
    parser.add_argument('--output', type=Path)
    arguments = parser.parse_args()
    result = calculate(arguments.invariants, arguments.max_weight,
                       arguments.extend_even_kernels, arguments.extend_odd_kernels,
                       arguments.algebra_indecomposables, arguments.generators_output)
    if arguments.output:
        arguments.output.write_text(json.dumps(result, indent=2)+'\n')
    print({'module_generator_lower_bound': result['nullcone_module'][
        'module_generators_in_computed_range']}, flush=True)
