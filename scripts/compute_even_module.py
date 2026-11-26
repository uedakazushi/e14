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
import hashlib
import json
from collections import Counter
from functools import lru_cache
from math import factorial, gcd, lcm
from pathlib import Path
from time import monotonic

import sympy as sp
from sympy.polys.matrices import DomainMatrix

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


class KernelCoordinates:
    """Faithful QQ coefficient coordinates on one fixed-weight D-kernel.

    Columns of D are the source monomials in ascending ordinary lex order,
    with variables a0,...,a5,b0,...,b7,c.  Its RREF free monomials contain
    no b7: the leading monomial of a D-invariant cannot contain b7, since
    its b7 derivative could not cancel.  Fixed weight determines the c
    exponent after the other exponents, so setting b7=0,c=1 preserves
    these coefficients.  Thus projection to these rows is an isomorphism
    on the kernel, not an approximate or modular rank calculation.

    ``pivots`` is intended for homogeneous D-invariants already verified
    by the caller.  ``complete`` adds canonical RREF kernel vectors only
    where the given invariant columns fail to span.
    """

    def __init__(self, weight, degrees=None):
        self.weight = weight
        self.full_kernel = degrees is None
        self.blocks = {}
        source, target = source_monomials(weight), source_monomials(weight, 1)
        for degree in sorted({sum(mon[:6]) for mon in source}):
            if degrees is not None and degree not in degrees:
                continue
            started = monotonic()
            src = [mon for mon in source if sum(mon[:6]) == degree]
            dst = [mon for mon in target if sum(mon[:6]) == degree]
            assert src == sorted(src)
            lookup = {mon: j for j, mon in enumerate(dst)}
            data = {}
            for j, mon in enumerate(src):
                for m, coefficient in derivative(mon).items():
                    data.setdefault(lookup[m], {})[j] = coefficient
            matrix = DomainMatrix(data, (len(dst), len(src)), sp.ZZ)
            # The automatic QQ heuristic can switch these almost triangular
            # sparse matrices to a much slower fraction-free elimination.
            reduced, pivot_columns = matrix.to_field().rref(method='GJ')
            pivot_set = set(pivot_columns)
            free = [j for j in range(len(src)) if j not in pivot_set]
            assert all(src[j][13] == 0 for j in free)
            rows = [next(iter(as_t([(1, src[j])]))) for j in free]
            assert len(set(rows)) == len(rows)
            self.blocks[degree] = {
                'source': src, 'target_count': len(dst),
                'pivots': tuple(pivot_columns), 'free': free, 'rows': rows,
                'rref': reduced.to_dod(),
            }
            print({'phase': 'kernel_coordinates', 'weight': weight,
                   'quintic_degree': degree, 'source': len(src),
                   'target': len(dst), 'rank_D': len(pivot_columns),
                   'dimension': len(free),
                   'seconds': round(monotonic()-started, 3)}, flush=True)
        self.dimension = sum(len(block['free']) for block in self.blocks.values())
        if self.full_kernel:
            assert self.dimension == hilbert(weight)[weight]

    @staticmethod
    def degree(polynomial):
        positions = [W.index(16-3*i) for i in range(6)]
        degrees = {sum(mon[i] for i in positions) for mon in polynomial}
        assert len(degrees) == 1, 'inhomogeneous quintic coefficient degree'
        return degrees.pop()

    def pivots(self, columns):
        """Column pivots after faithful coefficient projection, over QQ."""
        blocks = {}
        for index, polynomial in enumerate(columns):
            if polynomial:
                blocks.setdefault(self.degree(polynomial), []).append((index, polynomial))
        result = []
        for degree, block in blocks.items():
            rows = self.blocks[degree]['rows']
            data = {}
            for j, (_, polynomial) in enumerate(block):
                for i, monomial in enumerate(rows):
                    coefficient = polynomial.get(monomial, 0)
                    if coefficient:
                        data.setdefault(i, {})[j] = sp.QQ.convert(coefficient)
            matrix = DomainMatrix(data, (len(rows), len(block)), sp.QQ)
            selected = matrix.rref(method='GJ')[1]
            result.extend(block[j][0] for j in selected)
        return tuple(sorted(result))

    def generator(self, degree, free_position):
        """Primitive integral source polynomial of a canonical kernel vector."""
        block = self.blocks[degree]
        free_column = block['free'][free_position]
        vector = {free_column: sp.QQ.one}
        for i, pivot in enumerate(block['pivots']):
            coefficient = block['rref'].get(i, {}).get(free_column, sp.QQ.zero)
            if coefficient:
                vector[pivot] = -coefficient
        denominator = lcm(*(int(c.denominator) for c in vector.values()))
        integers = {j: int(c*denominator) for j, c in vector.items()}
        divisor = gcd(*integers.values())
        sign = 1 if integers[min(integers)] > 0 else -1
        terms = [(sign*c//divisor, list(block['source'][j]))
                 for j, c in sorted(integers.items())]
        dp = {}
        for coefficient, monomial in terms:
            assert sum(e*w for e, w in zip(monomial, SOURCE_WEIGHTS)) == self.weight
            assert sum(e*w for e, w in zip(monomial, SOURCE_ELL)) == 0
            for m, c in derivative(monomial).items():
                dp[m] = dp.get(m, 0)+coefficient*c
        assert not any(dp.values())
        polynomial = as_t(terms)
        projected = [polynomial.get(m, 0) for m in block['rows']]
        assert projected[free_position] and sum(bool(c) for c in projected) == 1
        return terms, polynomial

    def complete(self, columns):
        """Return old pivots, missing source generators, and exact block ranks."""
        old_pivots = self.pivots(columns)
        old_dimensions = Counter(self.degree(columns[j]) for j in old_pivots)
        selected, indices = [], []
        for degree, block in self.blocks.items():
            old_basis = [columns[j] for j in old_pivots if self.degree(columns[j]) == degree]
            if len(old_basis) == len(block['free']):
                continue
            # These singleton dictionaries represent coordinate vectors here;
            # they are not asserted to be invariant polynomials themselves.
            units = [{monomial: 1} for monomial in block['rows']]
            complement = self.pivots(old_basis+units)
            assert len(complement) == len(block['free'])
            for j in complement:
                if j >= len(old_basis):
                    free_position = j-len(old_basis)
                    selected.append(self.generator(degree, free_position))
                    indices.append({'quintic_degree': degree,
                                    'free_position': free_position,
                                    'source_column': block['free'][free_position]})
        assert len(old_pivots)+len(selected) == self.dimension
        metadata = {
            'kernel_block_dimensions': {d: len(b['free']) for d, b in self.blocks.items()},
            'old_product_block_ranks': dict(old_dimensions),
            'selected_kernel_indices': indices,
        }
        return old_pivots, selected, metadata

    def certificate(self):
        return {
            'weight': self.weight, 'dimension_R': hilbert(self.weight)[self.weight],
            'coordinate_dimension': self.dimension,
            'full_kernel': self.full_kernel,
            'coefficient_field': 'QQ',
            'source_variable_order': ['a'+str(i) for i in range(6)]
                                     +['b'+str(i) for i in range(8)]+['c'],
            'source_column_order': 'ascending ordinary lex within quintic degree',
            'T_weights': W, 'free_coefficient_isomorphism': True,
            'blocks': [{
                'quintic_degree': d, 'source_count': len(b['source']),
                'target_count': b['target_count'], 'rank_D': len(b['pivots']),
                'pivot_columns': list(b['pivots']), 'free_columns': b['free'],
                'free_source_monomials': [list(b['source'][j]) for j in b['free']],
                'free_T_monomials': [list(m) for m in b['rows']],
            } for d, b in self.blocks.items()],
        }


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


def weight45_46_covariants():
    """Four compact forms, with independently checked full source coefficients.

    Return (name, T polynomial, source terms) in each weight.  Transvectants
    are unnormalised.  We retain the displayed normalization in the source
    coefficients rather than silently rescaling these compact expressions.
    """
    a, b = sp.symbols('a0:6'), sp.symbols('b0:9')
    c, x, y = sp.symbols('c x y')
    f, g = list(reversed(a)), list(reversed(b))
    binary_g = sum(g[i]*x**(8-i)*y**i for i in range(9))

    def quadratic(order):
        p = sp.Poly(transvectant(binary_g, binary_g, order, x, y), x, y)
        degree = 16-2*order
        return [p.coeff_monomial(x**(degree-i)*y**i) for i in range(degree+1)]

    h, t, u = (quadratic(order) for order in (2, 4, 6))
    h2 = binary_power(h, 2, 7)
    h2t = binary_product(h2, t, 7)
    ht2 = binary_product(h, binary_power(t, 2, 5), 5)
    h2u = binary_product(h2, u, 5)
    expressions = [
        (45, 'c*(g,h^2*t)_7', c*source_transvectant(g, 8, h2t, 32, 7)),
        (45, 'c*(g,h*t^2)_5', c*source_transvectant(g, 8, ht2, 28, 5)),
        (45, 'c*(g,h^2*u)_5', c*source_transvectant(g, 8, h2u, 28, 5)),
        (46, '(f,g*h^2*u)_5', source_transvectant(
            f, 5, binary_product(g, h2u, 5), 36, 5)),
    ]
    result = {}
    for weight, name, expression in expressions:
        p = sp.Poly(expression.subs(b[8], c**2), *a, *b[:8], c, domain=sp.QQ)
        terms = [(int(coefficient), list(mon)) for mon, coefficient in p.terms()]
        dp = {}
        for coefficient, mon in terms:
            assert sum(e*w for e, w in zip(mon, SOURCE_WEIGHTS)) == weight
            assert sum(e*w for e, w in zip(mon, SOURCE_ELL)) == 0
            for m, scalar in derivative(mon).items():
                dp[m] = dp.get(m, 0)+coefficient*scalar
        assert terms and not any(dp.values()), name
        polynomial = as_t(terms)
        assert polynomial and all(sum(e*w for e, w in zip(mon, W)) == weight
                                  for mon in polynomial)
        result.setdefault(weight, []).append((name, polynomial, terms))
    return result


def weight51_covariant():
    """Source of c*(g**2,(g,g)_2**3)_11, including its full D check."""
    b = sp.symbols('b0:9')
    c, x, y = sp.symbols('c x y')
    g = list(reversed(b))
    binary_g = sum(g[i]*x**(8-i)*y**i for i in range(9))
    h = sp.Poly(transvectant(binary_g, binary_g, 2, x, y), x, y)
    hcoeff = [h.coeff_monomial(x**(12-i)*y**i) for i in range(13)]
    expression = c*source_transvectant(binary_power(g, 2, 11), 16,
                                      binary_power(hcoeff, 3, 11), 36, 11)
    polynomial = sp.Poly(expression.subs(b[8], c**2), *b[:8], c, domain=sp.QQ)
    assert all(coefficient.q == 1 for coefficient in polynomial.coeffs())
    terms = [(int(coefficient), [0]*6+list(mon))
             for mon, coefficient in polynomial.terms()]
    dp = {}
    for coefficient, mon in terms:
        assert sum(e*w for e, w in zip(mon, SOURCE_WEIGHTS)) == 51
        assert sum(e*w for e, w in zip(mon, SOURCE_ELL)) == 0
        for m, scalar in derivative(mon).items():
            dp[m] = dp.get(m, 0)+coefficient*scalar
    assert terms and not any(dp.values())
    t_polynomial = as_t(terms)
    assert t_polynomial and all(sum(e*w for e, w in zip(mon, W)) == 51
                                for mon in t_polynomial)
    return 'c*(g^2,h^3)_11', t_polynomial, terms


def even_product_covariant(weight):
    """Compact A-generators in weights 52 and 54, with full source checks.

    These are c^2*src(g,h)_5 times src(f,h*t)_4 or src(g,h*t)_5,
    respectively, where h=(g,g)_2 and t=(g,g)_4.
    """
    assert weight in (52, 54)
    a, b = sp.symbols('a0:6'), sp.symbols('b0:9')
    c, x, y = sp.symbols('c x y')
    f, g = list(reversed(a)), list(reversed(b))
    binary_g = sum(g[i]*x**(8-i)*y**i for i in range(9))
    quadratic_coefficients = []
    for order in (2, 4):
        p = sp.Poly(transvectant(binary_g, binary_g, order, x, y), x, y)
        degree = 16-2*order
        quadratic_coefficients.append([p.coeff_monomial(x**(degree-i)*y**i)
                                       for i in range(degree+1)])
    h, t = quadratic_coefficients
    left = source_transvectant(g, 8, h, 12, 5)
    right_source, right_degree, order = (f, 5, 4) if weight == 52 else (g, 8, 5)
    right = source_transvectant(right_source, right_degree,
                                binary_product(h, t, order), 20, order)
    polynomial = sp.Poly((c**2*left*right).subs(b[8], c**2),
                         *a, *b[:8], c, domain=sp.QQ)
    assert all(coefficient.q == 1 for coefficient in polynomial.coeffs())
    terms = [(int(coefficient), list(mon)) for mon, coefficient in polynomial.terms()]
    dp = {}
    for coefficient, mon in terms:
        assert sum(e*w for e, w in zip(mon, SOURCE_WEIGHTS)) == weight
        assert sum(e*w for e, w in zip(mon, SOURCE_ELL)) == 0
        for m, scalar in derivative(mon).items():
            dp[m] = dp.get(m, 0)+coefficient*scalar
    assert terms and not any(dp.values())
    t_polynomial = as_t(terms)
    assert t_polynomial and all(sum(e*w for e, w in zip(mon, W)) == weight
                                for mon in t_polynomial)
    name = ('c^2*src(g,h)_5*src(f,h*t)_4' if weight == 52 else
            'c^2*src(g,h)_5*src(g,h*t)_5')
    return name, t_polynomial, terms


def weight52_even_covariant():
    return even_product_covariant(52)


def weight54_even_covariant():
    return even_product_covariant(54)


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


def generator_table_binding(generators):
    """Bind names to their exact polynomials, independently of JSON ordering.

    Repeated monomials are combined, zeros removed, and exact rational
    coefficients and records sorted.  We do NOT identify scalar multiples:
    saved representatives and relations refer to these named polynomials.
    """
    records, names = [], set()
    for generator in generators:
        name = generator['name']
        if name in names:
            raise ValueError('Duplicate generator name: '+name)
        names.add(name)
        terms = {}
        for coefficient, monomial in generator['terms']:
            monomial = tuple(monomial)
            if len(monomial) != len(SOURCE_WEIGHTS) or any(
                    not isinstance(e, int) or e < 0 for e in monomial):
                raise ValueError('Invalid generator monomial: '+name)
            terms[monomial] = terms.get(monomial, sp.S.Zero)+sp.Rational(coefficient)
        records.append({
            'name': name, 'weight': int(generator['weight']),
            'terms': [[list(m), [int(c.p), int(c.q)]]
                      for m, c in sorted(terms.items()) if c],
        })
    records.sort(key=lambda record: (record['name'], record['weight']))
    payload = json.dumps(records, sort_keys=True, separators=(',', ':'), ensure_ascii=True)
    return {'schema': 'e14-exact-named-generators-v1', 'count': len(records),
            'sha256': hashlib.sha256(payload.encode('ascii')).hexdigest()}


def validate_resume_binding(source, previous):
    """Reject unbound legacy certificates or a different named generator basis."""
    expected = previous.get('generator_table_binding')
    if expected is None:
        raise ValueError('Legacy module certificate has no full generator-table digest; '
                         'recompute it without --resume-module.')
    actual = generator_table_binding(source['generators'])
    if actual != expected:
        raise ValueError('Full named generator-table digest does not match the module '
                         'certificate; its saved representatives cannot be reused.')
    return actual


def calculate_incremental(input_path, previous_path, bound, extend_kernels,
                          extend_odd_kernels, algebra_indecomposables,
                          generators_output=None, coordinate_output=None):
    """Compute exact quotients, optionally resuming a basis-bound certificate.

    The previous completion is a mathematical input, not re-proved by reading
    its JSON flags.  We record hashes and the exact reused range.  Generator
    invariance, gradings, Hilbert coefficients, and interface consistency are
    rechecked.  Without previous_path, every weight through bound is recomputed.
    """
    started = monotonic()
    source = json.loads(input_path.read_text())
    previous = json.loads(previous_path.read_text()) if previous_path else None
    resumed = previous is not None
    available = max(row['weight'] for row in source['dimensions'])
    assert bound >= 0
    if resumed:
        assert available < bound
        assert previous['maximum_weight'] == available
        assert previous['coefficient_field'] == 'QQ'
        validate_resume_binding(source, previous)
    if not resumed:
        input_format = 'source_coefficients_reverified_from_weight_zero'
    elif 'extension_verification' in source:
        verification = source['extension_verification']
        assert verification['field'] == 'QQ'
        assert verification['weight_bound'] == available
        assert verification['source_membership_verified'] is True
        assert verification['T_spanning_hilbert_verified'] is True
        assert verification['full_relation_kernels_verified'] is True
        input_format = 'completed_bounded_presentation'
    else:
        assert source['coefficient_field'] == 'QQ'
        assert source['all_R_weights_through_bound_verified'] is True
        input_format = 'completed_generator_certificate'
    assert source['weights'] == SOURCE_WEIGHTS
    assert source['torus_weights'] == [2*w for w in SOURCE_ELL]
    if resumed:
        assert previous['all_R_weights_through_bound_verified'] is True
        assert previous['even_spanning_hilbert_verified'] is True
        assert previous['source_derivatives_and_gradings_verified'] is True
    assert all(extend_odd_kernels if k % 2 else extend_kernels
               for k in range(available+1, bound+1))
    dimensions = hilbert(max(bound, available, 8))
    assert dimensions[1:8] == [0]*7
    # Presentation files omit degree zero; all source weights are positive,
    # so its invariant component consists exactly of the constants.
    assert {0: 1, **{r['weight']: r['dimension'] for r in source['dimensions']}} == {
        k: dimensions[k] for k in range(available+1)}
    dependencies = [{'path': str(path), 'sha256': hashlib.sha256(path.read_bytes()).hexdigest()}
                    for path in (input_path, previous_path) if path]
    first_weight = available+1 if resumed else 0
    scope = {'mode': 'resume' if resumed else 'full',
             'reused_completed_weights': [0, available] if resumed else None,
             'new_QQ_rank_weights': list(range(first_weight, bound+1)),
             'old_ranks_recomputed': not resumed,
             'relation_kernels_recomputed': False,
             'A_decomposables_method': 'parity partition of all R-generator monomials'}
    full_generators, generators = [], []
    for generator in source['generators']:
        assert 8 <= generator['weight'] <= available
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
        full_generators.append({key: generator[key] for key in ('name', 'weight', 'terms')})
        generators.append((generator['name'], generator['weight'], polynomial))
    by_name = {g['name']: g for g in full_generators}
    assert len(by_name) == len(full_generators)
    full_generators.sort(key=lambda g: (g['weight'], int(g['name'].rsplit('_', 1)[1])))
    order = {g['name']: j for j, g in enumerate(full_generators)}
    generators.sort(key=lambda g: order[g[0]])
    print({'phase': 'reuse_completed_input' if resumed else 'full_reverification',
           'input_bound': available, 'QQ_rank_weights': [first_weight, bound],
           'input_generator_count': len(generators),
           'old_ranks_recomputed': not resumed,
           'generator_D_and_gradings_rechecked': True}, flush=True)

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

    coordinates, bases, additions, extensions = {}, {}, [], []
    decomposable_bases, verified_dimensions = {}, []
    for weight in range(first_weight, bound+1):
        stage_start = monotonic()
        coordinate = coordinates[weight] = KernelCoordinates(weight)
        if coordinate_output:
            coordinate_output.write_text(json.dumps({
                'coefficient_field': 'QQ', 'dependencies': dependencies,
                'weights': [c.certificate() for c in coordinates.values()],
            }, indent=2)+'\n')
        candidates = products(weight)
        columns = [p for _, p in candidates]
        print({'phase': 'new_products', 'weight': weight,
               'columns': len(columns)}, flush=True)
        chosen, missing, metadata = coordinate.complete(columns)
        if weight <= available:
            assert not missing, ('input generators incomplete', weight)
        bases[weight] = [candidates[j] for j in chosen]
        decomposable_bases[weight] = [p for names, p in bases[weight] if len(names) >= 2]
        for index, (terms, polynomial) in enumerate(missing, 1):
            name = 'F'+str(weight)+'_'+str(index)
            assert name not in by_name
            generator = {'name': name, 'weight': weight, 'terms': terms}
            by_name[name] = generator
            full_generators.append(generator)
            additions.append(generator)
            generators.append((name, weight, polynomial))
            bases[weight].append(((name,), polynomial))
            metadata['selected_kernel_indices'][index-1]['name'] = name
        row = {'weight': weight, 'previous_product_rank': len(chosen),
               'dimension_R': coordinate.dimension, 'new_R_indecomposables': len(missing),
               'seconds': round(monotonic()-stage_start, 3), **metadata}
        if weight > available:
            extensions.append(row)
        indecomposables = coordinate.dimension-len(decomposable_bases[weight]) if weight else 0
        assert indecomposables == sum(g['weight'] == weight for g in full_generators)
        verified_dimensions.append({'weight': weight, 'dimension': coordinate.dimension,
                                    'decomposable_rank': len(decomposable_bases[weight]),
                                    'indecomposables_R': indecomposables})
        print({'phase': 'new_R_completion' if weight > available else 'verified_R_basis',
               **row, 'indecomposables_R': indecomposables}, flush=True)
        if missing:
            products.cache_clear()
        if generators_output and weight >= min(available, bound):
            generation_path = Path(str(generators_output).replace('{weight}', str(weight)))
            temporary_path = generation_path.with_name(generation_path.name+'.tmp')
            temporary_path.write_text(json.dumps({
                'coefficient_field': 'QQ', 'maximum_weight': weight,
                'variables': source['variables'], 'weights': SOURCE_WEIGHTS,
                'torus_weights': [2*w for w in SOURCE_ELL],
                'dimensions': [{'weight': k, 'dimension': dimensions[k]} for k in range(weight+1)],
                'generators': sorted(full_generators, key=lambda g: (g['weight'],
                                      int(g['name'].rsplit('_', 1)[1]))),
                'all_R_weights_through_bound_verified': True,
                'even_spanning_hilbert_verified': True, 'relations_computed': False,
                'verification_scope': {**scope, 'new_QQ_rank_weights': list(range(first_weight, weight+1))},
                'generator_table_binding': generator_table_binding(full_generators),
                'dependencies': dependencies, 'input_format': input_format,
            }, indent=2)+'\n')
            temporary_path.replace(generation_path)
            print({'phase': 'generator_output', 'path': str(generation_path),
                   'maximum_weight': weight, 'generator_count': len(full_generators)}, flush=True)

    compact_checks, compact_forms, explicit42 = {}, {}, {}
    if 41 in coordinates:
        compact_forms[41] = [('c*(f^2,g*(g,g)_2^2)_9', weight41_covariant(), None)]
    if 42 in coordinates:
        explicit42 = weight42_covariants()
        compact_forms[42] = [(name, explicit42[name], None) for name in
                             ('K_7_2', 'K_7_10', 'K_7_12', '(f^3,g^5)_13')]
    if any(weight in coordinates for weight in (43, 44)):
        for weight, forms in weight43_44_covariants().items():
            compact_forms[weight] = [(name, p, None) for name, p in forms]
    if any(weight in coordinates for weight in (45, 46)):
        compact_forms.update(weight45_46_covariants())
    if 51 in coordinates:
        compact_forms[51] = [weight51_covariant()]
    for weight, forms in compact_forms.items():
        if weight not in coordinates:
            continue
        coordinate = coordinates[weight]
        old_basis = decomposable_bases[weight]
        old_rank = len(old_basis)
        affected = {coordinate.degree(p) for _, p, _ in forms}
        relevant = [p for p in old_basis if coordinate.degree(p) in affected]
        selected = coordinate.pivots(relevant+[p for _, p, _ in forms])
        assert len(selected) == len(relevant)+len(forms)
        assert old_rank+len(forms) == dimensions[weight]
        compact_checks[weight] = {
            'dimension_R': dimensions[weight], 'rank_R_decomposables': old_rank,
            'quintic_degrees': sorted(affected), 'affected_block_old_rank': len(relevant),
            'affected_block_new_rank': len(selected),
            'verification': ('source D and both gradings, then T rank' if all(
                terms is not None for _, _, terms in forms) else 'T grading and exact rank'),
            'forms': [{'name': name, 'T_term_count': len(p),
                       **({'source_terms': terms} if terms is not None else {})}
                      for name, p, terms in forms],
        }
        print({'phase': 'compact_covariants', 'weight': weight,
               'affected_old_rank': len(relevant), 'affected_new_rank': len(selected),
               'names': [name for name, _, _ in forms]}, flush=True)

    equations = nullcone_equations()
    equation_labels = [{'name': f['name'], 'weight': f['weight']} for f in equations]
    rows, algebra_rows, explicit_even_checks = [], [], {}
    if resumed:
        assert previous['nullcone_module']['equations'] == equation_labels
        rows = list(previous['nullcone_module']['rows'])
        assert [r['weight'] for r in rows] == list(range(0, available+1, 2))
        assert all(r['dimension_A'] == dimensions[r['weight']] for r in rows)
        if algebra_indecomposables:
            algebra_rows = list(previous['algebra_indecomposable_rows'])
            assert [r['weight'] for r in algebra_rows] == list(range(2, available+1, 2))
    name_weights = {name: weight for name, weight, _ in generators}
    for weight in range(first_weight, bound+1):
        if weight % 2:
            continue
        coordinate, basis = coordinates[weight], bases[weight]
        stage_start = monotonic()
        ideal = []
        for f in equations:
            if f['weight'] <= weight:
                ideal.extend(mul(f['poly'], p) for _, p in products(weight-f['weight']))
        chosen = coordinate.pivots(ideal+[p for _, p in basis])
        assert len(chosen) == dimensions[weight]
        representatives = [list(basis[j-len(ideal)][0]) for j in chosen if j >= len(ideal)]
        row = {'weight': weight, 'dimension_A': dimensions[weight],
               'ideal_rank': len(chosen)-len(representatives),
               'quotient_dimension': len(representatives), 'representatives': representatives}
        rows.append(row)
        print({'phase': 'nullcone_module', **{k: v for k, v in row.items()
                                             if k != 'representatives'},
               'seconds': round(monotonic()-stage_start, 3)}, flush=True)
        if algebra_indecomposables and weight:
            stage_start = monotonic()
            # In even total weight, an R-generator monomial is A-decomposable
            # iff it has >=2 factors with an even factor, or >=4 odd factors.
            # Lower R spaces were verified above or in the bound resume input.
            decomposables = [p for names, p in products(weight)
                             if len(names) >= 2 and (len(names) >= 4 or
                                any(name_weights[name] % 2 == 0 for name in names))]
            chosen = coordinate.pivots(decomposables+[p for _, p in basis])
            assert len(chosen) == dimensions[weight]
            representatives = [list(basis[j-len(decomposables)][0])
                               for j in chosen if j >= len(decomposables)]
            row = {'weight': weight, 'dimension_A': dimensions[weight],
                   'indecomposables_A': len(representatives), 'representatives': representatives}
            algebra_rows.append(row)
            if weight == 42:
                assert len(representatives) == 5
                assert len(coordinate.pivots(decomposables+list(explicit42.values()))) == dimensions[42]
                compact_checks[42]['A_indecomposable_basis'] = list(explicit42)
            if weight in (52, 54):
                name, polynomial, terms = even_product_covariant(weight)
                degree = coordinate.degree(polynomial)
                relevant = [decomposables[j] for j in chosen if j < len(decomposables)
                            and coordinate.degree(decomposables[j]) == degree]
                compact_rank = len(coordinate.pivots(relevant+[polynomial]))
                assert len(representatives) == 1
                assert compact_rank == len(relevant)+1 == len(coordinate.blocks[degree]['free'])
                explicit_even_checks[weight] = {
                    'dimension_A': dimensions[weight],
                    'rank_A_decomposables': dimensions[weight]-1,
                    'quintic_degree': degree, 'affected_old_rank': len(relevant),
                    'affected_new_rank': compact_rank,
                    'verification': 'source D and both gradings, then A quotient rank',
                    'name': name, 'source_terms': terms, 'T_term_count': len(polynomial),
                }
            print({'phase': 'A_indecomposables', **{k: v for k, v in row.items()
                                                   if k != 'representatives'},
                   'seconds': round(monotonic()-stage_start, 3)}, flush=True)
    return {
        'coefficient_field': 'QQ', 'maximum_weight': bound, 'input_maximum_weight': available,
        'T_weights': W, 'source_derivatives_and_gradings_verified': True,
        'even_spanning_hilbert_verified': True, 'all_R_weights_through_bound_verified': True,
        'complete_module_generation': False,
        'verification_scope': scope,
        'dependencies': dependencies, 'input_format': input_format,
        'generator_table_binding': generator_table_binding(full_generators),
        'verified_R_dimensions': verified_dimensions,
        'additional_even_generators': [g for g in additions if g['weight'] % 2 == 0],
        'additional_odd_generators': [g for g in additions if g['weight'] % 2],
        'even_kernel_extensions': [r for r in extensions if r['weight'] % 2 == 0],
        'odd_kernel_extensions': [r for r in extensions if r['weight'] % 2],
        'weight41_explicit_covariant': compact_checks.get(41, {}),
        'weight42_explicit_covariants': compact_checks.get(42, {}),
        'weight43_44_explicit_covariants': {k: v for k, v in compact_checks.items() if k in (43, 44)},
        'weight45_46_explicit_covariants': {k: v for k, v in compact_checks.items() if k in (45, 46)},
        'weight51_explicit_covariant': compact_checks.get(51, {}),
        'weight52_explicit_even_covariant': explicit_even_checks.get(52, {}),
        'weight54_explicit_even_covariant': explicit_even_checks.get(54, {}),
        'kernel_coordinate_certificates': [c.certificate() for c in coordinates.values()],
        'algebra_indecomposable_rows': algebra_rows,
        'nullcone_module': {'equations': equation_labels, 'rows': rows,
                            'module_generators_in_computed_range': sum(r['quotient_dimension'] for r in rows)},
        'seconds': round(monotonic()-started, 3),
    }


def calculate(input_path, bound, extend_kernels=False, extend_odd_kernels=False,
              algebra_indecomposables=False, generators_output=None, coordinate_output=None):
    """Reverify every weight from zero; no previous module certificate is reused."""
    return calculate_incremental(input_path, None, bound, extend_kernels,
                                 extend_odd_kernels, algebra_indecomposables,
                                 generators_output, coordinate_output)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--invariants', required=True, type=Path)
    parser.add_argument('--max-weight', type=int, default=40)
    parser.add_argument('--extend-even-kernels', action='store_true',
                        help='Complete missing even kernels in increasing weight order.')
    parser.add_argument('--extend-odd-kernels', action='store_true',
                        help='Also complete missing odd kernels and verify all R weights.')
    parser.add_argument('--algebra-indecomposables', action='store_true')
    parser.add_argument('--generators-output', type=Path,
                        help='Write verified coefficient generators early; with --resume-module, {weight} gives per-weight files.')
    parser.add_argument('--resume-module', type=Path,
                        help='Reuse a completed module certificate matching the full generator input; only new weights are ranked.')
    parser.add_argument('--coordinate-output', type=Path,
                        help='Write the computed D-kernel free-coordinate certificates early.')
    parser.add_argument('--output', type=Path)
    arguments = parser.parse_args()
    if arguments.resume_module:
        result = calculate_incremental(
            arguments.invariants, arguments.resume_module, arguments.max_weight,
            arguments.extend_even_kernels, arguments.extend_odd_kernels,
            arguments.algebra_indecomposables, arguments.generators_output,
            arguments.coordinate_output)
    else:
        result = calculate(arguments.invariants, arguments.max_weight,
                           arguments.extend_even_kernels, arguments.extend_odd_kernels,
                           arguments.algebra_indecomposables, arguments.generators_output,
                           arguments.coordinate_output)
    if arguments.output:
        arguments.output.write_text(json.dumps(result, indent=2)+'\n')
    print({'module_generator_lower_bound': result['nullcone_module'][
        'module_generators_in_computed_range']}, flush=True)
