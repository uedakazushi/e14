#!/usr/bin/env python3
"""Construct actual odd seven-parameter quotient bases in weights above58.

Retained odd words are evaluated in the four-equation source quotient.
For k>58 both that target and every coefficient of J14,J16,T22 have
weight>27, where the four-parameter source comparison is an isomorphism.
The corrected Koszul dimensions of N4=M/I4M and N7=M/I7M bound the
extra ideal by dim(N4)-dim(N7).  A full augmented minor therefore proves
the saved quotient words are a basis over QQ.  No source GB7 is used.
Row elimination uses only the already certified four-source pivot
coordinates, whose faithfulness is checked by replaying every input word.
Multiplication always retains the full source normal forms.

Rows of weight<=58 are deliberately not claimed as seven-quotient bases.
The earlier R<=58 result supplies the low-degree generation input.  The
four-quotient certificate retains its correctly labelled low source images.
"""
import argparse
from functools import lru_cache
import hashlib
from itertools import combinations
import json
from pathlib import Path
from time import monotonic

import sympy as sp

from compute_even_quotient import Quotient, Rank, build_gb, enc, dec, source_generators, variables
from compute_odd_quotient import odd_source_generators, odd_four_dimension
from verify_odd_quotient_dimensions import odd_bigraded_dimension, SEVEN_BIDEGREES
from verify_source_quotient import seven_source_equations, check_sources


@lru_cache(None)
def odd_seven_dimension(d, e):
    if d < 0 or e < 0:
        return 0
    value = 0
    for size in range(8):
        for subset in combinations(SEVEN_BIDEGREES, size):
            a, b = sum(x[0] for x in subset), sum(x[1] for x in subset)
            value += (-1)**size * odd_bigraded_dimension(d-a, e-b)
            if size >= 3 and (a, b) == (d, e):
                value += (-1)**(size-3)
    assert value >= 0, (d, e, value)
    return value


def run(args):
    started = monotonic()
    four_path = Path(args.input_four)
    cert = json.loads(four_path.read_text())
    assert cert['schema'] == 'e14-odd-four-source-quotient-v1'
    assert cert['prefix'] == 4 and cert['complete']
    assert cert['previously_certified_R_bound'] == 58
    assert cert['source_comparison_injective_above_weight'] == 27
    assert 59 <= args.max_weight <= cert['max_weight'] <= 135
    assert args.max_weight % 2 == 1
    assert 1 <= cert['max_total'] < 64
    prime = cert['field_prime']
    assert sp.isprime(prime)
    for key, path in [('generators', args.generators), ('module', args.module)]:
        assert hashlib.sha256(Path(path).read_bytes()).hexdigest() == cert['input_files'][key]
    gb, serial = build_gb(4, prime)
    assert serial == cert['QQ_groebner']
    quotient_class, rank_class = Quotient, Rank
    if args.native:
        from source_quotient_kernel import NativeQuotient, NativeRank
        quotient_class, rank_class = NativeQuotient, NativeRank
    assert not args.compact or args.native
    ring = quotient_class(gb, prime, compact=True) if args.compact else quotient_class(gb, prime)
    even, binding = source_generators(args.generators, args.module, ring)
    odd = odd_source_generators(args.generators, ring)
    assert len(even) == 153 and len(odd) == 103
    assert binding == cert['input_binding']
    assert [g['word'] for g in even] == cert['even_candidate_words']
    assert [g['name'] for g in odd] == cert['odd_candidate_names']
    equations = seven_source_equations()
    source_checks = check_sources(equations)
    extra = []
    for i in range(4, 7):
        d, e = SEVEN_BIDEGREES[i]
        polynomial = sp.Poly(equations[i], *variables, domain=sp.QQ)
        reduced = ring.normal({enc(m): int(c.p)*pow(int(c.q), -1, prime) % prime
                               for m, c in polynomial.terms()})
        extra.append({'index': i, 'd': d, 'e': e, 'poly': reduced})

    @lru_cache(None)
    def evaluate(oi, word):
        if not word:
            return odd[oi]['poly']
        return ring.mul(even[word[0]]['poly'], evaluate(oi, word[1:]))

    def read_word(record, d, e):
        oi, word = record['odd'], tuple(record['even'])
        assert isinstance(oi, int) and 0 <= oi < len(odd)
        assert all(isinstance(i, int) and 0 <= i < len(even) for i in word)
        assert (odd[oi]['d']+sum(even[i]['d'] for i in word),
                odd[oi]['e']+sum(even[i]['e'] for i in word)) == (d, e)
        return oi, word

    all_points = sorted(((d, e) for d in range(args.max_weight//4+1)
                         for e in range(args.max_weight//6+1)
                         if 4*d+6*e+3 <= args.max_weight and d+e <= cert['max_total']),
                        key=lambda p: (4*p[0]+6*p[1]+3, p[0]))
    input_rows = [r for r in cert['rows'] if r['weight'] <= args.max_weight]
    assert [(r['d'], r['e']) for r in input_rows] == all_points
    four, four_pivots = {}, {}
    replay_columns = 0
    for row in input_rows:
        d, e, k = row['d'], row['e'], row['weight']
        assert k == 4*d+6*e+3
        assert row['quotient_dimension'] == odd_four_dimension(d, e)
        assert row['source_image_rank'] <= row['quotient_dimension']
        if k > 27:
            assert row['source_image_rank'] == row['quotient_dimension']
        assert len(row['basis_words']) == len(row['pivot_monomials']) == row['source_image_rank']
        words = [read_word(w, d, e) for w in row['basis_words']]
        pivots = [enc(tuple(pivot)) for pivot in row['pivot_monomials']]
        projection = frozenset(pivots)
        assert len(projection) == len(words)
        rank = rank_class(prime)
        for (oi, word), pivot in zip(words, pivots):
            column = {m: c for m, c in evaluate(oi, word).items() if m in projection}
            assert rank.insert(column) == pivot
        four[d, e] = words
        four_pivots[d, e] = projection
        replay_columns += len(words)
    print({'phase': 'four_replay', 'blocks': len(four), 'source_columns': replay_columns,
           'seconds': round(monotonic()-started, 3)}, flush=True)

    rows = []
    output = {
        'schema': 'e14-odd-seven-quotient-from-four-v1',
        'prefix': 7, 'source_groebner_prefix': 4, 'field_prime': prime,
        'min_weight': 59, 'max_weight': args.max_weight, 'max_total': cert['max_total'],
        'previously_certified_R_bound': 58,
        'four_source_comparison_injective_above_weight': 27,
        'input_four_sha256': hashlib.sha256(four_path.read_bytes()).hexdigest(),
        'input_binding': binding, 'input_files': cert['input_files'],
        'even_candidate_words': cert['even_candidate_words'],
        'odd_candidate_names': cert['odd_candidate_names'],
        'source_parameter_checks': source_checks,
        'four_source_blocks_replayed': len(four), 'four_source_columns_replayed': replay_columns,
        'arithmetic_backend': 'native-exact' if args.native else 'python-reference',
        'compact_storage': args.compact,
        'row_reduction_coordinates': 'certified-four-source-pivots',
        'rows': rows, 'complete': False, 'global_odd_generation_proved': False,
    }
    for d, e in all_points:
        k = 4*d+6*e+3
        if k <= 58:
            continue
        tick = monotonic()
        dim4, dim7 = odd_four_dimension(d, e), odd_seven_dimension(d, e)
        dim_ideal = dim4-dim7
        assert 0 <= dim_ideal <= dim4
        assert len(four[d, e]) == dim4
        projection = four_pivots[d, e]
        assert len(projection) == dim4
        def project(polynomial):
            return {m: c for m, c in polynomial.items() if m in projection}
        rank = rank_class(prime)
        products, ideal_pivots, ideal_tested = [], [], 0
        for f in extra:
            if len(products) == dim_ideal:
                break
            lower = d-f['d'], e-f['e']
            assert k-(4*f['d']+6*f['e']) > 27
            assert len(four.get(lower, [])) == odd_four_dimension(*lower)
            for oi, word in four.get(lower, []):
                column = ring.mul(f['poly'], evaluate(oi, word))
                ideal_tested += 1
                pivot = rank.insert(project(column))
                if pivot is not None:
                    products.append({'source_equation_index': f['index'],
                                     'coefficient_word': {'odd': oi, 'even': list(word)}})
                    ideal_pivots.append(list(dec(pivot)))
                    assert len(products) <= dim_ideal
                if len(products) == dim_ideal:
                    break
        assert len(products) == dim_ideal, ('ideal rank deficit', d, e, len(products), dim_ideal)
        selected, pivots, tested, source_terms = [], [], 0, 0
        for oi, word in four[d, e]:
            if len(selected) == dim7:
                break
            column = evaluate(oi, word)
            tested += 1
            pivot = rank.insert(project(column))
            if pivot is not None:
                selected.append({'odd': oi, 'even': list(word)})
                pivots.append(list(dec(pivot)))
                source_terms += len(column)
        assert len(selected) == dim7, ('quotient rank deficit', d, e, len(selected), dim7)
        assert len(rank.rows) == dim4
        row = {'d': d, 'e': e, 'weight': k, 'four_dimension': dim4,
               'ideal_dimension': dim_ideal, 'ideal_rank_mod_p': len(products),
               'quotient_dimension': dim7, 'quotient_rank_mod_p': len(selected),
               'actual_quotient_basis_certified': True,
               'ideal_products_tested': ideal_tested, 'quotient_words_tested': tested,
               'basis_source_terms': source_terms, 'seconds': round(monotonic()-tick, 3),
               'ideal_basis_products': products, 'ideal_pivot_monomials': ideal_pivots,
               'basis_words': selected, 'quotient_pivot_monomials': pivots}
        rows.append(row)
        print({key: value for key, value in row.items() if key not in
               ('basis_words', 'quotient_pivot_monomials', 'ideal_basis_products', 'ideal_pivot_monomials')}, flush=True)
        output['seconds'] = round(monotonic()-started, 3)
        Path(args.output).write_text(json.dumps(output, indent=2)+'\n')
    output['complete'] = True
    output['global_odd_generation_proved'] = args.max_weight == 135 and cert['max_total'] >= 28
    output['total_four_dimension'] = sum(r['four_dimension'] for r in rows)
    output['total_quotient_dimension'] = sum(r['quotient_dimension'] for r in rows)
    output['total_ideal_dimension'] = sum(r['ideal_dimension'] for r in rows)
    output['nonzero_quotient_blocks'] = sum(r['quotient_dimension'] > 0 for r in rows)
    output['seconds'] = round(monotonic()-started, 3)
    Path(args.output).write_text(json.dumps(output, indent=2)+'\n')
    print({key: output[key] for key in ('complete', 'nonzero_quotient_blocks',
           'total_four_dimension', 'total_quotient_dimension', 'total_ideal_dimension', 'seconds')}, flush=True)
    return output


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input-four', required=True)
    parser.add_argument('--generators', required=True)
    parser.add_argument('--module', required=True)
    parser.add_argument('--output', required=True)
    parser.add_argument('--max-weight', type=int, default=87)
    parser.add_argument('--native', action='store_true')
    parser.add_argument('--compact', action='store_true')
    run(parser.parse_args())
