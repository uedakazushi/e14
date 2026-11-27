"""Extend the known odd generation using the faithful four-form quotient.

The 103 odd input generators are multiplied by the 153 even candidates.
Every retained column is an actual source polynomial after removing its c.
For odd weights >27 the map from M/(Q2,J10,Q3,G12)M to the source D-kernel
is injective (indeed an isomorphism); see odd:source-quotient-high-degree.
The corrected Koszul Hilbert function gives an upper bound in all weights.
In weights <=58 we only build the image, allowing its finite-length kernel.
Reaching that Hilbert dimension above58 proves generation inductively from
the previously certified bound58.  A rank deficit is inconclusive.
"""
import argparse
from collections import Counter
from functools import lru_cache
import hashlib
from itertools import combinations
import json
from pathlib import Path
from time import monotonic

import sympy as sp

from compute_even_quotient import Quotient, Rank, build_gb, dec, enc, source_generators
from verify_odd_quotient_dimensions import odd_bigraded_dimension, SEVEN_BIDEGREES


@lru_cache(None)
def odd_four_dimension(d, e):
    if d < 0 or e < 0:
        return 0
    value = 0
    for size in range(5):
        for indices in combinations(range(4), size):
            fd = sum(SEVEN_BIDEGREES[i][0] for i in indices)
            fe = sum(SEVEN_BIDEGREES[i][1] for i in indices)
            value += (-1)**size*odd_bigraded_dimension(d-fd, e-fe)
            if size >= 3 and (fd, fe) == (d, e):
                value += (-1)**(size-3)
    assert value >= 0
    return value


def odd_source_generators(path, ring):
    result = []
    for record in json.loads(Path(path).read_text())['generators']:
        if record['weight'] % 2 == 0:
            continue
        polynomial, degrees = {}, set()
        for coefficient, monomial in record['terms']:
            assert monomial[-1] % 2 == 1
            source = tuple(monomial[:-1])+((monomial[-1]-1)//2,)
            d, e = sum(source[:6]), sum(source[6:])
            assert 4*d+6*e+3 == record['weight']
            degrees.add((d, e))
            key = enc(source)
            polynomial[key] = (polynomial.get(key, 0)+coefficient) % ring.p
        assert len(degrees) == 1
        d, e = degrees.pop()
        result.append({'name': record['name'], 'd': d, 'e': e,
                       'weight': record['weight'], 'poly': ring.normal(polynomial)})
    return result


def run(args):
    assert sp.isprime(args.prime) and 59 <= args.max_weight <= 135
    assert args.max_weight % 2 == 1 and 1 <= args.max_total < 64
    start = monotonic()
    old = json.loads(Path(args.resume).read_text()) if args.resume else None
    input_files = {key: hashlib.sha256(Path(path).read_bytes()).hexdigest()
                   for key, path in [('generators', args.generators), ('module', args.module)]}
    if old is not None:
        assert old['schema'] == 'e14-odd-four-source-quotient-v1'
        assert old['prefix'] == 4 and old['complete']
        assert old['field_prime'] == args.prime
        assert old['previously_certified_R_bound'] == 58
        assert old['source_comparison_injective_above_weight'] == 27
        assert 59 <= old['max_weight'] <= args.max_weight and old['max_weight'] % 2 == 1
        assert 1 <= old['max_total'] <= args.max_total
        assert old['input_files'] == input_files
    groebner, serialized = build_gb(4, args.prime)
    if old is not None:
        assert old['QQ_groebner'] == serialized
    quotient_class, rank_class = Quotient, Rank
    if args.native:
        from source_quotient_kernel import NativeQuotient, NativeRank
        quotient_class, rank_class = NativeQuotient, NativeRank
    assert not args.compact or args.native
    ring = (quotient_class(groebner, args.prime, compact=True) if args.compact
            else quotient_class(groebner, args.prime))
    # This validates all even and odd source inputs over ZZ before reduction.
    even, binding = source_generators(args.generators, args.module, ring)
    odd = odd_source_generators(args.generators, ring)
    assert len(even) == 153 and len(odd) == 103
    old_rows = {}
    if old is not None:
        assert old['input_binding'] == binding
        assert old['even_candidate_words'] == [g['word'] for g in even]
        assert old['odd_candidate_names'] == [g['name'] for g in odd]
        old_rows = {(row['d'], row['e']): row for row in old['rows']}
        old_points = {(d, e) for d in range(old['max_weight']//4+1)
                      for e in range(old['max_weight']//6+1)
                      if 4*d+6*e+3 <= old['max_weight'] and d+e <= old['max_total']}
        assert set(old_rows) == old_points and len(old_rows) == len(old['rows'])

    @lru_cache(None)
    def word_value(odd_index, word):
        if not word:
            return odd[odd_index]['poly']
        return ring.mul(even[word[0]]['poly'], word_value(odd_index, word[1:]))

    points = sorted(((d, e) for d in range(args.max_weight//4+1)
                     for e in range(args.max_weight//6+1)
                     if 4*d+6*e+3 <= args.max_weight and d+e <= args.max_total),
                    key=lambda point: (4*point[0]+6*point[1]+3, point[0]))
    output = {
        'schema': 'e14-odd-four-source-quotient-v1',
        'field_prime': args.prime, 'prefix': 4,
        'max_weight': args.max_weight, 'max_total': args.max_total,
        'previously_certified_R_bound': 58,
        'source_comparison_injective_above_weight': 27,
        'input_binding': binding,
        'input_files': input_files,
        'even_candidate_words': [g['word'] for g in even],
        'odd_candidate_names': [g['name'] for g in odd],
        'QQ_groebner': serialized, 'rows': [],
        'complete': False, 'global_odd_generation_proved': False,
        'arithmetic_backend': 'native-exact' if args.native else 'python-reference',
        'compact_storage': args.compact,
    }
    if old is not None:
        output['replayed_input_sha256'] = hashlib.sha256(Path(args.resume).read_bytes()).hexdigest()
    bases = {}
    deficit = False
    for d, e in points:
        k = 4*d+6*e+3
        started = monotonic()
        target = odd_four_dimension(d, e)
        rank = rank_class(args.prime)
        selected, pivots, tested = [], [], 0

        def insert(polynomial, odd_index, word):
            nonlocal tested
            tested += 1
            pivot = rank.insert(polynomial)
            if pivot is not None:
                selected.append((polynomial, odd_index, word))
                pivots.append(pivot)
                assert len(selected) <= target, ('exceeds quotient upper bound', d, e, len(selected), target)

        replay = old_rows.get((d, e))
        if replay is not None:
            assert replay['weight'] == k
            assert replay['quotient_dimension'] == target
            assert replay['high_degree_comparison_applies'] == (k > 27)
            assert replay['new_generation_test'] == (k > 58)
            expected_rank = replay['source_image_rank']
            assert 0 <= expected_rank <= target
            if k > 58:
                assert expected_rank == target
            assert len(replay['basis_words']) == len(replay['pivot_monomials']) == expected_rank
            for record, expected_pivot in zip(replay['basis_words'], replay['pivot_monomials']):
                oi, word = record['odd'], tuple(record['even'])
                assert isinstance(oi, int) and 0 <= oi < len(odd)
                assert all(isinstance(i, int) and 0 <= i < len(even) for i in word)
                assert (odd[oi]['d']+sum(even[i]['d'] for i in word),
                        odd[oi]['e']+sum(even[i]['e'] for i in word)) == (d, e)
                insert(word_value(oi, word), oi, word)
                assert len(selected) == tested
                assert pivots[-1] == enc(tuple(expected_pivot))
        elif target:
            for index, generator in enumerate(odd):
                if (generator['d'], generator['e']) == (d, e):
                    insert(generator['poly'], index, ())
            for index, generator in enumerate(even):
                if len(selected) == target:
                    break
                if not generator['poly']:
                    continue
                lower = (d-generator['d'], e-generator['e'])
                for value, odd_index, word in bases.get(lower, []):
                    product = ring.mul(generator['poly'], value)
                    insert(product, odd_index, (index,)+word)
                    if len(selected) == target:
                        break
        bases[d, e] = selected
        row = {'d': d, 'e': e, 'weight': k, 'quotient_dimension': target,
               'source_image_rank': len(selected), 'products_tested': tested,
               'high_degree_comparison_applies': k > 27,
               'new_generation_test': k > 58,
               'basis_words': [{'odd': oi, 'even': list(word)} for _, oi, word in selected],
               'pivot_monomials': [list(dec(pivot)) for pivot in pivots],
               'source_terms': sum(len(value) for value, _, _ in selected),
               'replayed': replay is not None,
               'seconds': round(monotonic()-started, 3)}
        output['rows'].append(row)
        print({key: row[key] for key in ('d', 'e', 'weight', 'quotient_dimension',
                                        'source_image_rank', 'products_tested', 'seconds')}, flush=True)
        output['seconds'] = round(monotonic()-start, 3)
        Path(args.output).write_text(json.dumps(output, indent=2)+'\n')
        if k > 58 and len(selected) != target:
            deficit = True
            print({'phase': 'rank_deficit', 'weight': k, 'd': d, 'e': e,
                   'not_a_characteristic_zero_deficit_certificate': True}, flush=True)
            break
    output['complete'] = not deficit
    output['global_odd_generation_proved'] = not deficit and args.max_weight == 135 and args.max_total >= 28
    output['new_nonzero_blocks'] = sum(row['new_generation_test'] and row['quotient_dimension'] > 0
                                      for row in output['rows'])
    output['new_quotient_dimension'] = sum(row['quotient_dimension']
                                          for row in output['rows'] if row['new_generation_test'])
    output['seconds'] = round(monotonic()-start, 3)
    Path(args.output).write_text(json.dumps(output, indent=2)+'\n')
    print({key: output[key] for key in ('complete', 'new_nonzero_blocks',
                                      'new_quotient_dimension', 'seconds')}, flush=True)
    return output


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--generators', required=True)
    parser.add_argument('--module', required=True)
    parser.add_argument('--output', required=True)
    parser.add_argument('--prime', type=int, default=32003)
    parser.add_argument('--max-weight', type=int, default=71)
    parser.add_argument('--max-total', type=int, default=28)
    parser.add_argument('--native', action='store_true')
    parser.add_argument('--compact', action='store_true',
                        help='compact native polynomial storage; requires --native')
    parser.add_argument('--resume',
                        help='complete earlier certificate; every saved word and pivot is replayed')
    run(parser.parse_args())
