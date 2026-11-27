#!/usr/bin/env python3
"""Exact QQ products of the 15 pure-octic odd generators in the 21 even ones.

All 120 unordered products, including the weight-102 square, are solved on
the faithful b7=0,c=1 chart.  A prime is used only to select a nonsingular
coefficient minor.  The coefficients are then solved over QQ, and every
identity is checked in the full polynomial ring ZZ[b0,...,b7,c] after
clearing denominators.  No source quotient or specialization proves the
final identities.  This is a product table, not an algebra presentation.
"""

import argparse
import hashlib
import json
from collections import defaultdict
from functools import lru_cache
from itertools import combinations_with_replacement
from math import lcm
from pathlib import Path
from time import monotonic

from flint import fmpq_mat, fmpz_mpoly_ctx, nmod_mat

from compute_boundary_module import derivative
from compute_even_module import generator_table_binding
from verify_parity_completion import even_bigraded_dimension


def matrix_pivots(matrix):
    reduced, rank = matrix.rref()
    answer = []
    start = 0
    for row in range(rank):
        while not reduced[row, start]:
            start += 1
        answer.append(start)
        start += 1
    return answer


def run(args):
    started = monotonic()
    source = json.loads(args.generators.read_text())
    module = json.loads(args.module.read_text())
    binding = generator_table_binding(source['generators'])
    assert binding == module['generator_table_binding']
    names = {g['name']: g for g in source['generators']}
    words = [word for row in module['algebra_indecomposable_rows']
             for word in row['representatives']]
    assert len(words) == 153
    full_ctx = fmpz_mpoly_ctx.get(tuple('b'+str(i) for i in range(8))+('c',), 'lex')
    chart_ctx = fmpz_mpoly_ctx.get(tuple('b'+str(i) for i in range(7)), 'lex')
    full, chart = {}, {}
    for g in source['generators']:
        if any(sum(m[:6]) for _, m in g['terms']):
            continue
        terms = {}
        reduced = {}
        dp = defaultdict(int)
        for coefficient, m in g['terms']:
            assert isinstance(coefficient, int) and coefficient
            assert len(m) == 15 and all(isinstance(x, int) and x >= 0 for x in m)
            assert not any(m[:6])
            assert sum(x*w for x, w in zip(m, [4]*6+[6]*8+[3])) == g['weight']
            assert sum(x*w for x, w in zip(m, list(range(-4, 2))+list(range(-6, 2))+[1])) == 0
            terms[tuple(m[6:])] = terms.get(tuple(m[6:]), 0)+coefficient
            if not m[13]:
                reduced[tuple(m[6:13])] = reduced.get(tuple(m[6:13]), 0)+coefficient
            for mon, c in derivative(m).items():
                dp[mon] += coefficient*c
        assert not any(dp.values())
        full[g['name']] = full_ctx.from_dict(terms)
        chart[g['name']] = chart_ctx.from_dict(reduced)

    odd = [g for g in source['generators'] if g['weight'] % 2 and g['name'] in full]
    even = [(index, word) for index, word in enumerate(words)
            if all(name in full for name in word)]
    assert len(odd) == 15 and len(even) == 21
    even_full, even_chart, degrees = {}, {}, {}
    for index, word in even:
        p, q, weight = full_ctx.constant(1), chart_ctx.constant(1), 0
        for name in word:
            p *= full[name]
            q *= chart[name]
            weight += names[name]['weight']
        assert weight % 6 == 0
        even_full[index], even_chart[index], degrees[index] = p, q, weight//6
    indices = [index for index, _ in even]

    @lru_cache(None)
    def monomials(degree, start=0):
        if degree == 0:
            return ((),)
        return tuple((indices[j],)+tail for j in range(start, len(indices))
                     if degrees[indices[j]] <= degree
                     for tail in monomials(degree-degrees[indices[j]], j))

    @lru_cache(None)
    def chart_word(word):
        if not word:
            return chart_ctx.constant(1)
        return even_chart[word[0]]*chart_word(word[1:])

    @lru_cache(None)
    def full_word(word):
        if not word:
            return full_ctx.constant(1)
        return even_full[word[0]]*full_word(word[1:])

    pairs = defaultdict(list)
    for left, right in combinations_with_replacement(odd, 2):
        weight = left['weight']+right['weight']
        assert weight % 6 == 0
        if weight <= args.max_weight:
            pairs[weight//6].append((left['name'], right['name']))
    result = {
        'schema': 'e14-exact-odd-products-v1',
        'scope': 'all pure-octic unordered pairs up to the stated weight',
        'coefficient_field': 'QQ', 'max_weight': args.max_weight,
        'input_files': {'generators': hashlib.sha256(args.generators.read_bytes()).hexdigest(),
                        'module': hashlib.sha256(args.module.read_bytes()).hexdigest()},
        'input_binding': binding, 'candidate_words': words,
        'pure_octic_even_indices': indices,
        'odd_generators': [g['name'] for g in odd],
        'prime_for_minor_selection_only': args.prime,
        'blocks': [], 'relations': [], 'complete': False,
        'full_source_identities_verified': False,
        'all_5356_odd_products_computed': False,
    }

    def save():
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(result, separators=(',', ':'))+'\n')

    for e, block_pairs in sorted(pairs.items()):
        block_start = monotonic()
        candidates = monomials(e)
        polynomials = [chart_word(word).to_dict() for word in candidates]
        coordinates = sorted(set().union(*(p.keys() for p in polynomials)))
        matrix = nmod_mat([[int(p.get(m, 0)) % args.prime for p in polynomials]
                           for m in coordinates], args.prime)
        selected = matrix_pivots(matrix)
        dimension = even_bigraded_dimension(0, e)
        assert len(selected) == dimension, (e, len(selected), dimension)
        basis = [polynomials[i] for i in selected]
        basis_words = [candidates[i] for i in selected]
        transpose = nmod_mat([[int(p.get(m, 0)) % args.prime for m in coordinates]
                              for p in basis], args.prime)
        selected_rows = matrix_pivots(transpose)
        assert len(selected_rows) == dimension
        rows = [coordinates[i] for i in selected_rows]
        exact_matrix = fmpq_mat([[int(p.get(m, 0)) for p in basis] for m in rows])
        targets = [(chart[left]*chart[right]).to_dict() for left, right in block_pairs]
        rhs = fmpq_mat([[int(target.get(m, 0)) for target in targets] for m in rows])
        coefficients = exact_matrix.solve(rhs, algorithm='dixon')
        assert exact_matrix*coefficients == rhs
        counts = []
        for j, (left, right) in enumerate(block_pairs):
            nonzero = [(coefficients[i, j], basis_words[i]) for i in range(dimension)
                       if coefficients[i, j]]
            denominator = lcm(*(int(c.denominator) for c, _ in nonzero))
            # Final certificate: an exact identity in the original source ring.
            reconstructed = full_ctx.constant(0)
            for coefficient, word in nonzero:
                reconstructed += int(coefficient*denominator)*full_word(word)
            assert reconstructed == denominator*full[left]*full[right], (left, right)
            result['relations'].append({
                'pair': [left, right], 'weight': 6*e, 'd': 0, 'e': e,
                'terms': [[str(c), list(word)] for c, word in nonzero],
                'full_source_identity_verified': True,
            })
            counts.append(len(nonzero))
        block = {'weight': 6*e, 'd': 0, 'e': e, 'dimension_A': dimension,
                 'candidate_monomials': len(candidates), 'source_chart_coordinates': len(coordinates),
                 'pairs': len(block_pairs), 'relation_terms': sum(counts),
                 'maximum_relation_terms': max(counts),
                 'seconds': round(monotonic()-block_start, 3)}
        result['blocks'].append(block)
        print(block, flush=True)
        save()
    result['complete'] = True
    result['full_source_identities_verified'] = True
    result['all_120_pure_octic_products_computed'] = len(result['relations']) == 120
    result['seconds'] = round(monotonic()-started, 3)
    save()
    print({k: result[k] for k in ('complete', 'all_120_pure_octic_products_computed', 'seconds')}, flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--generators', required=True, type=Path)
    parser.add_argument('--module', required=True, type=Path)
    parser.add_argument('--max-weight', type=int, default=102)
    parser.add_argument('--prime', type=int, default=32003)
    parser.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()
    assert 42 <= args.max_weight <= 102
    run(args)
