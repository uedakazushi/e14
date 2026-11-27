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
    groebner, serialized = build_gb(4, args.prime)
    quotient_class, rank_class = Quotient, Rank
    if args.native:
        from source_quotient_kernel import NativeQuotient, NativeRank
        quotient_class, rank_class = NativeQuotient, NativeRank
    ring = quotient_class(groebner, args.prime)
    # This validates all even and odd source inputs over ZZ before reduction.
    even, binding = source_generators(args.generators, args.module, ring)
    odd = odd_source_generators(args.generators, ring)
    assert len(even) == 153 and len(odd) == 103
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
        'input_files': {key: hashlib.sha256(Path(path).read_bytes()).hexdigest()
                        for key, path in [('generators', args.generators), ('module', args.module)]},
        'even_candidate_words': [g['word'] for g in even],
        'odd_candidate_names': [g['name'] for g in odd],
        'QQ_groebner': serialized, 'rows': [],
        'complete': False, 'global_odd_generation_proved': False,
    }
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

        if target:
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
    run(parser.parse_args())
