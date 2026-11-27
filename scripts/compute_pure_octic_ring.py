#!/usr/bin/env python3
"""Assemble and minimize the full pure-octic ring presentation.

The complete A_g presentation, complete M_g presentation, and all 120 odd
products give a presentation on 36 variables.  Four even variables are
specified odd products and are eliminated literally.  Formal QQ ranks,
together with the exact Hilbert function, minimize the resulting complete
32-variable presentation.  No new stopping-bound conjecture is used.
"""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
import hashlib
import json
from math import gcd, lcm
from pathlib import Path
from time import monotonic

from flint import fmpz_mat, fmpz_mpoly_ctx, nmod_mat

from compute_pure_octic_algebra import pivots
from verify_parity_completion import even_bigraded_dimension
from verify_odd_quotient_dimensions import odd_bigraded_dimension


def normalize(terms):
    combined = defaultdict(Fraction)
    for coefficient, word in terms:
        combined[tuple(sorted(word))] += Fraction(coefficient)
    combined = {word: value for word, value in combined.items() if value}
    if not combined:
        return None
    denominator = lcm(*(value.denominator for value in combined.values()))
    integral = {word: int(value*denominator) for word, value in combined.items()}
    common = gcd(*integral.values())
    if integral[min(integral)] < 0:
        common = -common
    return [[value//common, list(word)] for word, value in sorted(integral.items())]


def run(args):
    started = monotonic()
    source, even, odd, products = [json.loads(path.read_text()) for path in
                                  (args.generators, args.even_algebra, args.odd_relations, args.odd_products)]
    assert even['complete'] and odd['complete'] and products['complete']
    binding = even['input_binding']
    assert binding == odd['input_binding'] == products['input_binding']
    assert all(data['input_files']['generators'] == hashlib.sha256(args.generators.read_bytes()).hexdigest()
               for data in (even, odd, products))
    assert even['candidate_words'] == odd['candidate_words']
    generators = [generator for generator in source['generators']
                  if all(not any(m[:6]) for _, m in generator['terms'])]
    assert len(generators) == 32
    names = [generator['name'] for generator in generators]
    lookup = {name: i for i, name in enumerate(names)}
    weights = [generator['weight'] for generator in generators]
    assert all(weight % 3 == 0 for weight in weights)
    even_images = [tuple(lookup[name] for name in word) for word in even['candidate_words']]
    odd_images = [lookup[name] for name in odd['odd_generators']]
    assert sum(len(word) == 1 for word in even_images) == 17
    assert sum(len(word) == 2 for word in even_images) == 4
    assert len(odd_images) == 15

    def image(word):
        return tuple(index for i in word for index in even_images[i])

    transformed, zero_count, duplicate_count = [], 0, 0
    seen = set()

    def add(weight, terms, family):
        nonlocal zero_count, duplicate_count
        normal = normalize(terms)
        if normal is None:
            zero_count += 1
            return
        assert all(sum(weights[i] for i in word) == weight for _, word in normal)
        key = tuple((coefficient, tuple(word)) for coefficient, word in normal)
        if key in seen:
            duplicate_count += 1
            return
        seen.add(key)
        transformed.append({'weight': weight, 'terms': normal, 'assembly_family': family})

    for relation in even['relations']:
        add(relation['weight'], [(coefficient, image(word)) for coefficient, word in relation['terms']], 'even')
    for relation in odd['relations']:
        add(relation['weight'], [(coefficient, (odd_images[index],)+image(word))
                                 for coefficient, index, word in relation['terms']], 'odd_linear')
    global_to_local = {global_index: i for i, global_index in enumerate(even['even_global_indices'])}
    pair_count = 0
    for relation in products['relations']:
        if not all(name in odd['odd_generators'] for name in relation['pair']):
            continue
        pair_count += 1
        terms = [(Fraction(1), tuple(lookup[name] for name in relation['pair']))]
        terms += [(-Fraction(coefficient), image([global_to_local[i] for i in word]))
                  for coefficient, word in relation['terms']]
        add(relation['weight'], terms, 'odd_product')
    assert pair_count == 120
    relation_bound = max(relation['weight'] for relation in transformed)
    assert relation_bound == 108

    ctx = fmpz_mpoly_ctx.get(tuple('b'+str(i) for i in range(8))+('c',), 'lex')
    source_values = [ctx.from_dict({tuple(m[6:]): c for c, m in generator['terms']}) for generator in generators]

    @lru_cache(maxsize=256)
    def source_word(word):
        return ctx.constant(1) if not word else source_values[word[0]]*source_word(word[1:])

    for relation in transformed:
        value = ctx.constant(0)
        for coefficient, word in relation['terms']:
            value += coefficient*source_word(tuple(word))
        assert not value

    @lru_cache(None)
    def monomials(weight, start=0):
        if weight < 0:
            return ()
        if weight == 0:
            return ((),)
        return tuple((i,)+tail for i in range(start, 32) if weights[i] <= weight
                     for tail in monomials(weight-weights[i], i))

    minimal, checks = [], []
    for weight in range(0, relation_bound+1, 3):
        block_started = monotonic()
        words = monomials(weight)
        positions = {word: i for i, word in enumerate(words)}
        dimension = even_bigraded_dimension(0, weight//6) if weight % 6 == 0 else odd_bigraded_dimension(0, (weight-3)//6)
        old = []
        for relation in minimal:
            for multiplier in monomials(weight-relation['weight']):
                row = {}
                for coefficient, word in relation['terms']:
                    target = tuple(sorted(tuple(word)+multiplier))
                    row[positions[target]] = coefficient
                old.append(row)
        current = [relation for relation in transformed if relation['weight'] == weight]
        new = [{positions[tuple(word)]: coefficient for coefficient, word in relation['terms']}
               for relation in current]
        matrix = nmod_mat(len(words), len(old)+len(new), 32003)
        for column, row in enumerate(old+new):
            for i, value in row.items():
                matrix[i, column] = value % 32003
        selected = pivots(matrix)
        rank = len(selected)
        assert rank == len(words)-dimension, (weight, rank, len(words), dimension)
        added = [column-len(old) for column in selected if column >= len(old)]
        old_rank = rank-len(added)
        exact_old_rank = None
        if added:
            exact_old = fmpz_mat(len(old), len(words))
            for i, row in enumerate(old):
                for column, value in row.items():
                    exact_old[i, column] = value
            exact_old_rank = exact_old.rank()
            assert exact_old_rank == old_rank, (weight, exact_old_rank, old_rank)
            del exact_old
        for index in added:
            minimal.append({'weight': current[index]['weight'], 'terms': current[index]['terms']})
        check = {'weight': weight, 'formal_monomials': len(words), 'dimension_R': dimension,
                 'kernel_dimension': rank, 'old_ideal_rank': old_rank,
                 'old_ideal_rank_QQ_when_new_relations': exact_old_rank,
                 'added_relations': len(added), 'seconds': round(monotonic()-block_started, 3)}
        checks.append(check)
        print(check, flush=True)
        del matrix
    result = {'schema': 'e14-pure-octic-full-ring-v1', 'coefficient_ring': 'QQ',
              'input_files': {key: hashlib.sha256(path.read_bytes()).hexdigest()
                              for key, path in [('generators', args.generators), ('even_algebra', args.even_algebra),
                                                ('odd_relations', args.odd_relations), ('odd_products', args.odd_products)]},
              'input_binding': binding, 'generator_names': names, 'generator_weights': weights,
              'assembly': {'even_relations': len(even['relations']), 'odd_linear_relations': len(odd['relations']),
                           'odd_products': pair_count, 'variables_before_elimination': 36,
                           'eliminated_even_variables': [{'even_index': i, 'odd_generator_word': list(word)}
                                                        for i, word in enumerate(even_images) if len(word) == 2],
                           'zero_transformed_relations': zero_count, 'duplicate_transformed_relations': duplicate_count,
                           'nonzero_distinct_complete_relations': len(transformed)},
              'relations': minimal, 'degree_checks': checks, 'complete': True,
              'theoretical_relation_bound_from_complete_assembly': relation_bound,
              'original_source_ZZ_identities_verified': True, 'minimal_relations_QQ_verified': True,
              'summary': {'generators': 32, 'relations': len(minimal),
                          'relation_terms': sum(len(relation['terms']) for relation in minimal),
                          'maximum_relation_weight': max(relation['weight'] for relation in minimal),
                          'relation_weight_distribution': dict(sorted(Counter(relation['weight'] for relation in minimal).items())),
                          'seconds': round(monotonic()-started, 3)}}
    args.output.write_text(json.dumps(result, separators=(',', ':'))+'\n')
    print(result['summary'], flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--generators', required=True, type=Path)
    parser.add_argument('--even-algebra', required=True, type=Path)
    parser.add_argument('--odd-relations', required=True, type=Path)
    parser.add_argument('--odd-products', required=True, type=Path)
    parser.add_argument('--output', required=True, type=Path)
    run(parser.parse_args())
