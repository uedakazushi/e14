#!/usr/bin/env python3
"""Independent full-source and QQ-minimality check of the pure-octic ring.

The finite stopping bound is independently read from the complete even
presentation, odd-module presentation, and odd-product table.  Its
mathematical justification is the parity-presentation assembly followed by
four literal variable eliminations.  This checker does not import the
assembler or use its selected rows, pivots, or intermediate relations.
"""
import argparse
from collections import Counter, defaultdict
from functools import lru_cache
import hashlib
from itertools import combinations_with_replacement
import json
from pathlib import Path
from time import monotonic

from flint import fmpz_mat, fmpz_mpoly_ctx, nmod_mat


def verify(args):
    started = monotonic()
    paths = [('generators', args.generators), ('even_algebra', args.even_algebra),
             ('odd_relations', args.odd_relations), ('odd_products', args.odd_products)]
    source, even, odd, products = [json.loads(path.read_text()) for _, path in paths]
    certificate = json.loads(args.certificate.read_text())
    assert certificate['schema'] == 'e14-pure-octic-full-ring-v1' and certificate['complete']
    for key, path in paths:
        assert certificate['input_files'][key] == hashlib.sha256(path.read_bytes()).hexdigest()
    assert even['complete'] and odd['complete'] and products['complete']
    canonical, pure = [], []
    for generator in source['generators']:
        terms = defaultdict(int)
        for coefficient, monomial in generator['terms']:
            assert type(coefficient) is int and coefficient
            terms[tuple(monomial)] += coefficient
        terms = {m: c for m, c in terms.items() if c}
        canonical.append({'name': generator['name'], 'weight': generator['weight'],
                          'terms': [[list(m), [c, 1]] for m, c in sorted(terms.items())]})
        if all(not any(m[:6]) for m in terms):
            pure.append((generator['name'], generator['weight'], terms))
    canonical.sort(key=lambda item: (item['name'], item['weight']))
    binding = {'schema': 'e14-exact-named-generators-v1', 'count': len(canonical),
               'sha256': hashlib.sha256(json.dumps(canonical, sort_keys=True, separators=(',', ':'),
                                                   ensure_ascii=True).encode('ascii')).hexdigest()}
    assert binding == certificate['input_binding'] == even['input_binding'] == odd['input_binding'] == products['input_binding']
    names, weights = [item[0] for item in pure], [item[1] for item in pure]
    assert len(pure) == 32 and names == certificate['generator_names'] and weights == certificate['generator_weights']
    odd_names = [name for name, weight, _ in pure if weight % 2]
    assert len(odd_names) == 15 and odd_names == odd['odd_generators']
    assert even['candidate_words'] == odd['candidate_words']
    assert len(even['candidate_words']) == 21
    assert sorted(len(word) for word in even['candidate_words']) == [1]*17+[2]*4
    assert all(name in odd_names for word in even['candidate_words'] if len(word) == 2 for name in word)
    pair_rows = [relation for relation in products['relations']
                 if all(name in odd_names for name in relation['pair'])]
    expected_pairs = {tuple(sorted(pair)) for pair in combinations_with_replacement(odd_names, 2)}
    assert len(pair_rows) == 120 and {tuple(sorted(row['pair'])) for row in pair_rows} == expected_pairs
    bound = max(max(row['weight'] for row in even['relations']), max(row['weight'] for row in odd['relations']),
                max(row['weight'] for row in pair_rows))
    assert bound == 108 == certificate['theoretical_relation_bound_from_complete_assembly']
    del products, pair_rows

    ctx = fmpz_mpoly_ctx.get(tuple('b'+str(i) for i in range(8))+('c',), 'lex')
    values = []
    for name, weight, terms in pure:
        derivative = defaultdict(int)
        for monomial, coefficient in terms.items():
            assert len(monomial) == 15 and all(type(n) is int and n >= 0 for n in monomial)
            assert 6*sum(monomial[6:14])+3*monomial[-1] == weight
            assert sum((i-6)*monomial[6+i] for i in range(8))+monomial[-1] == 0
            for i in range(8):
                if monomial[6+i]:
                    shifted = list(monomial)
                    shifted[6+i] -= 1
                    shifted[7+i if i < 7 else 14] += 1 if i < 7 else 2
                    derivative[tuple(shifted)] += coefficient*monomial[6+i]*(i+1)
        assert not any(derivative.values())
        values.append(ctx.from_dict({m[6:]: c for m, c in terms.items()}))

    @lru_cache(maxsize=256)
    def source_word(word):
        return ctx.constant(1) if not word else values[word[0]]*source_word(word[1:])

    relations = certificate['relations']
    counts, total_terms = Counter(), 0
    for relation in relations:
        weight = relation['weight']
        assert type(weight) is int and 0 < weight <= bound
        actual, seen = ctx.constant(0), set()
        for coefficient, word in relation['terms']:
            assert type(coefficient) is int and coefficient
            assert word == sorted(word) and all(type(i) is int and 0 <= i < 32 for i in word)
            assert sum(weights[i] for i in word) == weight and tuple(word) not in seen
            seen.add(tuple(word))
            actual += coefficient*source_word(tuple(word))
        assert seen and not actual
        counts[weight] += 1
        total_terms += len(relation['terms'])

    # Independent bounded-character enumeration in nine binary coefficients.
    maximum = bound//6
    character = [[0]*(8*maximum+1) for _ in range(maximum+1)]
    character[0][0] = 1
    for index in range(9):
        for degree in range(1, maximum+1):
            for index_sum in range(index, 8*degree+1):
                character[degree][index_sum] += character[degree-1][index_sum-index]

    @lru_cache(None)
    def exponents(weight, position=0):
        if weight < 0:
            return ()
        if position == 32:
            return ((),) if weight == 0 else ()
        return tuple((power,)+tail for power in range(weight//weights[position]+1)
                     for tail in exponents(weight-power*weights[position], position+1))

    def formal_terms(relation):
        return [(coefficient, tuple(word.count(i) for i in range(32))) for coefficient, word in relation['terms']]

    prepared = [(relation['weight'], formal_terms(relation)) for relation in relations]
    checks = []
    for weight in range(0, bound+1, 3):
        block_started = monotonic()
        monomials = exponents(weight)
        positions = {word: i for i, word in enumerate(monomials)}
        if weight % 6 == 0:
            e = weight//6
            dimension = character[e][2*e]-(character[e][2*e-1] if e else 0)
        else:
            e = (weight-3)//6
            dimension = character[e][2*e+1]-character[e][2*e] if e else 0
        rows, old_rows = [], []
        for relation_weight, terms in prepared:
            for multiplier in exponents(weight-relation_weight):
                row = {positions[tuple(a+b for a, b in zip(word, multiplier))]: coefficient
                       for coefficient, word in terms}
                rows.append(row)
                if relation_weight < weight:
                    old_rows.append(row)
        matrix = nmod_mat(len(rows), len(monomials), 32003)
        for i, row in enumerate(rows):
            for j, coefficient in row.items():
                matrix[i, j] = coefficient % 32003
        rank = matrix.rank()
        kernel_dimension = len(monomials)-dimension
        assert rank == kernel_dimension, (weight, rank, kernel_dimension)
        old_rank = kernel_dimension
        if counts[weight]:
            exact = fmpz_mat(len(old_rows), len(monomials))
            for i, row in enumerate(old_rows):
                for j, coefficient in row.items():
                    exact[i, j] = coefficient
            old_rank = exact.rank()
            assert kernel_dimension-old_rank == counts[weight], weight
            del exact
        check = {'weight': weight, 'formal_monomials': len(monomials), 'dimension_R': dimension,
                 'kernel_dimension': kernel_dimension, 'rank_mod_32003': rank,
                 'old_rank_QQ': old_rank, 'minimal_relations': counts[weight],
                 'seconds': round(monotonic()-block_started, 3)}
        checks.append(check)
        print(check, flush=True)
        del matrix
    result = {'schema': 'e14-pure-octic-full-ring-independent-check-v1', 'status': 'PASS',
              'certificate_sha256': hashlib.sha256(args.certificate.read_bytes()).hexdigest(),
              'input_files': certificate['input_files'], 'input_binding': binding,
              'generators': 32, 'relations': len(relations), 'relation_terms': total_terms,
              'maximum_relation_weight': max(counts), 'checked_through_weight': bound,
              'relation_weight_distribution': dict(sorted(counts.items())),
              'source_ZZ_identities_and_generator_derivatives_verified': True,
              'complete_kernel_in_checked_degrees': True, 'minimal_relations_QQ_verified': True,
              'producer_imported': False, 'producer_pivots_or_source_chart_used': False,
              'all_degree_input': 'complete Ag, Mg, and 120 odd-product presentations; parity assembly and four eliminations',
              'degree_checks': checks, 'seconds': round(monotonic()-started, 3)}
    args.output.write_text(json.dumps(result, indent=2)+'\n')
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--generators', required=True, type=Path)
    parser.add_argument('--even-algebra', required=True, type=Path)
    parser.add_argument('--odd-relations', required=True, type=Path)
    parser.add_argument('--odd-products', required=True, type=Path)
    parser.add_argument('--certificate', required=True, type=Path)
    parser.add_argument('--output', required=True, type=Path)
    print(json.dumps(verify(parser.parse_args())), flush=True)
