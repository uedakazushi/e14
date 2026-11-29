#!/usr/bin/env python3
"""Exact QQ cokernels for E7 deficiency torsion and negative restriction.

2026-11-29 / v1.0.  Only the finite exceptional range is enumerated:
a >= 1 and 3*a + 5*b < 2*s + 5.  For a=0 restriction is the identity;
surjectivity in the complementary range is a separate theorem, proved in
papers/sections/e7_restriction.tex, e7def:all-supports.  The Cech cokernel
D7:B_{-s-1}->B_{-s} is completely covered by 3*a+5*b<=2*s: raising is
surjective at every positive target Cartan weight.  Thus these are full
cokernel calculations for each specified s, not truncations in Hodge weight.
Their geometric identification with finite-length torsion in E_h is a
separate mathematical argument.  A zero restriction cokernel alone does not
establish the Cohen--Macaulay property of E_h.

No source certificates or symbolic-algebra packages are needed.  Integer
derivation matrices are eliminated over fractions.Fraction.  Character
multiplicities independently check every kernel dimension.  Generated JSON
belongs in build/ and need not be committed.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from math import gcd, lcm
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


@lru_cache(None)
def compositions(total, count):
    if count == 1:
        return ((total,),)
    return tuple((first,) + tail for first in range(total + 1)
                 for tail in compositions(total - first, count - 1))


@lru_cache(None)
def monomials(a_count, a_degree, b_degree, ell):
    result = []
    bs = defaultdict(list)
    for beta in compositions(b_degree, 8):
        bs[sum((j - 6) * e for j, e in enumerate(beta))].append(beta)
    for alpha in compositions(a_degree, a_count):
        weight = sum((i - 4) * e for i, e in enumerate(alpha))
        result.extend(alpha + beta for beta in bs[ell - weight])
    return tuple(sorted(result))


def subtract_multiple(vector, row, factor):
    for key, value in row.items():
        new = vector.get(key, 0) - factor * value
        if new:
            vector[key] = new
        else:
            vector.pop(key, None)


def primitive(poly):
    if not poly:
        return {}
    denominator = lcm(*(Fraction(c).denominator for c in poly.values()))
    values = {m: int(c * denominator) for m, c in poly.items()}
    common = gcd(*values.values())
    if values[min(values)] < 0:
        common = -common
    return {m: c // common for m, c in sorted(values.items())}


class Span:
    """Exact column span; optional witnesses record domain polynomials."""
    def __init__(self):
        self.rows = {}

    def insert(self, vector, witness=None):
        vector = {m: Fraction(c) for m, c in vector.items() if c}
        witness = (None if witness is None else
                   {m: Fraction(c) for m, c in witness.items() if c})
        while vector:
            pivot = min(vector)
            if pivot not in self.rows:
                factor = vector[pivot]
                vector = {m: c / factor for m, c in vector.items()}
                if witness is not None:
                    witness = {m: c / factor for m, c in witness.items()}
                self.rows[pivot] = (vector, witness)
                return True, witness
            row, previous = self.rows[pivot]
            factor = vector[pivot]
            subtract_multiple(vector, row, factor)
            if witness is not None:
                assert previous is not None
                subtract_multiple(witness, previous, factor)
        return False, witness

    def remainder(self, vector):
        vector = {m: Fraction(c) for m, c in vector.items() if c}
        remainder = {}
        while vector:
            pivot = min(vector)
            if pivot in self.rows:
                subtract_multiple(vector, self.rows[pivot][0], vector[pivot])
            else:
                remainder[pivot] = vector.pop(pivot)
        return remainder

    def basis(self):
        return [primitive(row) for _, (row, _) in sorted(self.rows.items())]


def derivative(poly, a_count):
    result = defaultdict(int)
    for mon, coefficient in poly.items():
        for i, power in enumerate(mon):
            if not power or i in (a_count - 1, a_count + 7):
                continue
            factor = i + 1 if i < a_count else i - a_count + 1
            target = list(mon)
            target[i] -= 1
            target[i + 1] += 1
            result[tuple(target)] += coefficient * power * factor
    return {m: c for m, c in result.items() if c}


def lowering(poly):
    """Lowering for V5+V7: F(a_i)=(6-i)a_{i-1}, F(b_j)=(8-j)b_{j-1}."""
    result = defaultdict(int)
    for mon, coefficient in poly.items():
        for i, power in enumerate(mon):
            if not power or i in (0, 6):
                continue
            factor = 6 - i if i < 6 else 14 - i
            target = list(mon)
            target[i] -= 1
            target[i - 1] += 1
            result[tuple(target)] += coefficient * power * factor
    return {m: c for m, c in result.items() if c}


def restrict(poly):
    return {mon[:5] + mon[6:]: c for mon, c in poly.items() if mon[5] == 0}


@lru_cache(None)
def sym_character(order, degree):
    spaces = [Counter() for _ in range(degree + 1)]
    spaces[0][0] = 1
    for weight in range(-order, order + 1, 2):
        for d in range(1, degree + 1):
            for old, count in tuple(spaces[d - 1].items()):
                spaces[d][old + weight] += count
    return spaces[degree]


def character_kernel(a_count, a_degree, b_degree, ell):
    if a_degree < 0 or b_degree < 0:
        return 0
    weight = 2 * ell + (9 - a_count) * a_degree + 5 * b_degree
    if weight < 0:
        return 0
    aa = sym_character(a_count - 1, a_degree)
    bb = sym_character(7, b_degree)
    return sum(c * (bb[weight - w] - bb[weight + 2 - w])
               for w, c in aa.items())


def derivation_kernel(a_count, a_degree, b_degree, ell):
    domain = monomials(a_count, a_degree, b_degree, ell)
    codomain = set(monomials(a_count, a_degree, b_degree, ell + 1))
    span = Span()
    kernel = []
    for mon in domain:
        image = derivative({mon: 1}, a_count)
        assert set(image) <= codomain
        independent, witness = span.insert(image, {mon: 1})
        if not independent:
            relation = primitive(witness)
            assert relation and not derivative(relation, a_count)
            kernel.append(relation)
    assert len(kernel) + len(span.rows) == len(domain)
    assert len(kernel) == character_kernel(a_count, a_degree, b_degree, ell)
    return kernel, len(domain), len(codomain), len(span.rows)


def encode(poly):
    return [[int(c), list(m)] for m, c in sorted(poly.items())]


def polynomial_text(poly, a_count):
    variables = [f'a{i}' for i in range(a_count)] + [f'b{i}' for i in range(8)]
    terms = []
    for mon, coefficient in sorted(poly.items(), reverse=True):
        factors = [name if p == 1 else f'{name}^{p}'
                   for name, p in zip(variables, mon) if p]
        magnitude = abs(coefficient)
        body = '*'.join(([str(magnitude)] if magnitude != 1 or not factors else []) + factors)
        terms.append(('- ' if coefficient < 0 else '+ ') + body)
    return ' '.join(terms).removeprefix('+ ')


def verify_uniform_witnesses():
    def monomial(powers):
        result = [0] * 14
        for i, power in powers.items():
            result[i] = power
        return tuple(result)

    for i in range(14):
        variable = {monomial({i: 1}): 1}
        commutator = derivative(lowering(variable), 6)
        subtract_multiple(commutator, lowering(derivative(variable, 6)), 1)
        weight = 2 * i - 5 if i < 6 else 2 * (i - 6) - 7
        assert commutator == {next(iter(variable)): weight}

    polynomials = {
        'a0': {monomial({0: 1}): 1},
        'b0': {monomial({6: 1}): 1},
        'G5': {monomial({i: 1, 6 + j: 1}): c for c, i, j in
               [(5, 0, 5), (-3, 1, 4), (3, 2, 3), (-5, 3, 2), (15, 4, 1), (-105, 5, 0)]},
        'G7': {monomial({i: 1, 6 + j: 1}): c for c, i, j in
               [(2, 0, 3), (-2, 1, 2), (3, 2, 1), (-7, 3, 0)]},
    }
    expected = {'a0': (-4, -5, 4), 'b0': (-6, -7, 6),
                'G5': (-5, -2, 10), 'G7': (-7, -6, 10)}
    verified = {}
    for name, polynomial in polynomials.items():
        assert polynomial and not lowering(polynomial)
        degrees = set()
        for mon in polynomial:
            a, b = sum(mon[:6]), sum(mon[6:])
            ell = sum((i - 4) * mon[i] for i in range(6))
            ell += sum((j - 6) * mon[6 + j] for j in range(8))
            degrees.add((ell, 2 * ell + 3 * a + 5 * b, 4 * a + 6 * b))
        assert degrees == {expected[name]}
        ell, cartan, hodge = expected[name]
        assert cartan < 0
        image = Span()
        for mon in monomials(6, a, b, ell - 1):
            image.insert(derivative({mon: 1}, 6))
        remainder = primitive(image.remainder(polynomial))
        assert remainder
        verified[name] = {'polynomial': encode(polynomial),
                          'text': polynomial_text(polynomial, 6),
                          'ell': ell, 'Cartan_weight': cartan, 'Hodge_weight': hodge,
                          'lowering_is_zero': True, 'direct_QQ_nonimage': True,
                          'primitive_cokernel_remainder': encode(remainder)}
    return {
        'status': 'PASS', 'commutator_D_F_equals_H_on_generators': 14,
        'witnesses': verified,
        'families': {
            'even_s_ge_4': 'a0^p*b0^q with 4*p+6*q=s',
            's_5_or_odd_s_ge_9': 'G5*a0^p*b0^q with 4*p+6*q=s-5',
            's_7': 'G7',
        },
        'scope': 'Exact integer identities for the family generators; their products are nonzero lowest vectors because lowering is a derivation and the coefficient ring is a domain. Semisimple sl2 theory supplies their nonzero cokernel classes for all s>=4.',
    }


def compute_block(s, a, b, include_bases):
    source, src_n, src_m, src_rank = derivation_kernel(6, a, b, -s)
    target, tgt_n, tgt_m, tgt_rank = derivation_kernel(5, a, b, -s)
    image = Span()
    restriction_kernel = []
    for polynomial in source:
        restricted = restrict(polynomial)
        assert not derivative(restricted, 5)
        independent, witness = image.insert(restricted, polynomial)
        if not independent:
            relation = primitive(witness)
            assert relation and not derivative(relation, 6) and not restrict(relation)
            restriction_kernel.append(relation)
    assert len(restriction_kernel) == character_kernel(6, a - 1, b, -s - 1)
    image_basis = image.basis()
    quotient = Span()
    for polynomial in image_basis:
        assert quotient.insert(polynomial)[0]
    cokernel = []
    for polynomial in target:
        remainder = primitive(quotient.remainder(polynomial))
        if remainder:
            assert not derivative(remainder, 5)
            assert quotient.insert(remainder)[0]
            cokernel.append(remainder)
    assert len(quotient.rows) == len(target)
    assert len(image.rows) + len(restriction_kernel) == len(source)
    weight = 4 * a + 6 * b
    record = {
        's': s, 'h': 29 + s, 'bidegree': [a, b], 'Hodge_weight': weight,
        'source_D_shape': [src_m, src_n], 'source_D_rank_QQ': src_rank,
        'target_D_shape': [tgt_m, tgt_n], 'target_D_rank_QQ': tgt_rank,
        'source_kernel_dimension': len(source), 'target_kernel_dimension': len(target),
        'restriction_kernel_dimension': len(restriction_kernel),
        'restriction_image_dimension': len(image_basis), 'cokernel_dimension': len(cokernel),
        'cokernel_basis': [encode(p) for p in cokernel],
        'cokernel_polynomials': [polynomial_text(p, 5) for p in cokernel],
        'finite_length_image_weight_in_E_h': weight + 68,
    }
    if include_bases:
        record.update({
            'source_kernel_basis': [encode(p) for p in source],
            'target_kernel_basis': [encode(p) for p in target],
            'restriction_kernel_basis': [encode(p) for p in restriction_kernel],
            'restriction_image_basis': [encode(p) for p in image_basis],
        })
    return record


def compute_cech_block(s, a, b, include_bases):
    """Coker of D7: B_{-s-1} -> B_{-s}, before any geometric identification."""
    domain = monomials(6, a, b, -s - 1)
    target = monomials(6, a, b, -s)
    image = Span()
    for mon in domain:
        polynomial = derivative({mon: 1}, 6)
        assert set(polynomial) <= set(target)
        image.insert(polynomial)
    image_basis = image.basis()
    cokernel = []
    for mon in target:
        remainder = primitive(image.remainder({mon: 1}))
        if remainder:
            assert image.insert(remainder)[0]
            cokernel.append(remainder)
    assert len(image.rows) == len(target)
    weight = -2 * s + 3 * a + 5 * b
    aa, bb = sym_character(5, a), sym_character(7, b)
    expected = (sum(c * (bb[weight - w] - bb[weight - 2 - w])
                    for w, c in aa.items()) if weight <= 0 else 0)
    assert len(cokernel) == expected
    record = {
        's': s, 'h': 29 + s, 'bidegree': [a, b], 'Hodge_weight': 4 * a + 6 * b,
        'target_Cartan_weight': weight,
        'D_shape': [len(target), len(domain)], 'D_rank_QQ': len(image_basis),
        'cokernel_dimension': len(cokernel),
        'cokernel_basis': [encode(p) for p in cokernel],
        'cokernel_polynomials': [polynomial_text(p, 6) for p in cokernel],
        'weight_after_shift_minus_72': 4 * a + 6 * b + 72,
    }
    if include_bases:
        record['D_image_basis'] = [encode(p) for p in image_basis]
    return record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--s', nargs='+', type=int, default=list(range(11)))
    parser.add_argument('--include-bases', action='store_true')
    parser.add_argument('--output', type=Path,
                        default=ROOT / 'build/e7/deficiency-torsion.json')
    args = parser.parse_args()
    if any(s < 0 for s in args.s):
        parser.error('all s must be nonnegative')
    records = []
    totals = {}
    for s in sorted(set(args.s)):
        blocks = [compute_block(s, a, b, args.include_bases)
                  for a in range(1, (2 * s + 4) // 3 + 1)
                  for b in range((2 * s + 4 - 3 * a) // 5 + 1)]
        records.extend(blocks)
        totals[str(s)] = {
            'blocks': len(blocks),
            'cokernel_dimension': sum(r['cokernel_dimension'] for r in blocks),
            'nonzero_blocks': [r['bidegree'] for r in blocks if r['cokernel_dimension']],
        }
        print(json.dumps({'s': s, **totals[str(s)]}), flush=True)
    result = {
        'status': 'PASS', 'field': 'QQ', 's_values': sorted(set(args.s)),
        'source_variables': [f'a{i}' for i in range(6)] + [f'b{i}' for i in range(8)],
        'target_variables': [f'a{i}' for i in range(5)] + [f'b{i}' for i in range(8)],
        'polynomial_encoding': 'list of [integer coefficient, exponent vector]',
        'finite_range': 'a>=1, b>=0, 3*a+5*b<2*s+5',
        'global_input': 'a=0 identity; complementary surjectivity from e7def:all-supports',
        'method': 'QQ derivation kernels, restriction image, quotient bases; independent sl2 character dimensions',
        'scope': 'Computes the full finite restriction cokernel using the stated external surjectivity theorem; does not infer depth or CM of E_h when the cokernel is zero.',
        'totals': totals, 'blocks': records,
        'uniform_lowest_witnesses': verify_uniform_witnesses(),
    }
    cech_blocks = []
    cech_totals = {}
    for s in sorted(set(args.s)):
        blocks = [compute_cech_block(s, a, b, args.include_bases)
                  for a in range(2 * s // 3 + 1)
                  for b in range((2 * s - 3 * a) // 5 + 1)]
        cech_blocks.extend(blocks)
        distribution = Counter()
        for r in blocks:
            distribution[r['weight_after_shift_minus_72']] += r['cokernel_dimension']
        cech_totals[str(s)] = {
            'blocks': len(blocks),
            'cokernel_dimension': sum(r['cokernel_dimension'] for r in blocks),
            'nonzero_blocks': [r['bidegree'] for r in blocks if r['cokernel_dimension']],
            'weight_distribution_after_shift_minus_72': {
                str(k): v for k, v in sorted(distribution.items()) if v},
        }
        print(json.dumps({'cech_s': s, **cech_totals[str(s)]}), flush=True)
    result['cech'] = {
        'map': 'D7: B_{ell=-s-1} -> B_{ell=-s}',
        'finite_range': 'a,b>=0, 3*a+5*b<=2*s',
        'global_input': 'sl2 raising is surjective at positive target Cartan weight, so no other coefficient bidegrees contribute',
        'scope': 'Full algebraic cokernel at every specified s; identification with geometric finite-length torsion requires the separate Cech argument.',
        'totals': cech_totals, 'blocks': cech_blocks,
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2) + '\n')
    print(f'PASS: {len(records)} restriction blocks, {len(cech_blocks)} Cech blocks; wrote {args.output}', flush=True)


if __name__ == '__main__':
    main()
