#!/usr/bin/env python3
"""Verify odd seven-quotient bases by independent augmented minors.

The checker uses Python quotient arithmetic and NumPy row elimination,
instead of the production native arithmetic and sparse rank selection.
Candidates are reconstructed in the original c-polynomial ring before
c**2=b8 and removal of one c from odd words.  A separate character DP
recomputes the corrected four- and seven-parameter Hilbert dimensions.

Only weights>=59 are accepted.  The nonzero augmented minor has size
dim(N4); the exact Hilbert upper bound dim(N4)-dim(N7) on the extra ideal
then proves quotient independence over QQ.  This avoids assigning a
whole-module interpretation to the low-degree source images.
"""
import argparse
from functools import lru_cache
import hashlib
from itertools import combinations
import json
from math import comb
from pathlib import Path
from time import monotonic

import numpy as np
import sympy as sp

import compute_even_quotient as cq
from verify_hilbert_rational import rational_coefficients
from verify_source_quotient import seven_source_equations, check_sources


def determinant_mod(matrix, prime):
    array = np.array(matrix, dtype=np.int64)
    determinant = 1
    for j in range(len(array)):
        nonzero = np.flatnonzero(array[j:, j])
        assert len(nonzero), ('singular augmented minor', j, len(array))
        r = j+int(nonzero[0])
        if r != j:
            array[[j, r]] = array[[r, j]]
            determinant = -determinant
        pivot = int(array[j, j])
        determinant = determinant*pivot % prime
        if j+1 < len(array):
            factor = array[j+1:, j]*pow(pivot, -1, prime) % prime
            array[j+1:, j:] = (array[j+1:, j:]-factor[:, None]*array[j, j:]) % prime
    return determinant % prime


def verify(args):
    started = monotonic()
    gp, mp, fp, cp = map(Path, (args.generators, args.module, args.input_four, args.certificate))
    data = json.loads(gp.read_text())
    four, seven = json.loads(fp.read_text()), json.loads(cp.read_text())
    assert four['schema'] == 'e14-odd-four-source-quotient-v1'
    assert seven['schema'] == 'e14-odd-seven-quotient-from-four-v1'
    assert four['prefix'] == 4 and seven['prefix'] == 7 and seven['source_groebner_prefix'] == 4
    assert four['complete'] and seven['complete']
    assert four['previously_certified_R_bound'] == seven['previously_certified_R_bound'] == 58
    assert four['source_comparison_injective_above_weight'] == 27
    assert seven['four_source_comparison_injective_above_weight'] == 27
    assert seven['min_weight'] == 59 <= seven['max_weight'] <= four['max_weight'] <= 135
    assert seven['max_weight'] % 2 == four['max_weight'] % 2 == 1
    assert seven['max_total'] == four['max_total'] and 1 <= four['max_total'] < 64
    assert seven['input_four_sha256'] == hashlib.sha256(fp.read_bytes()).hexdigest()
    prime = four['field_prime']
    assert prime == seven['field_prime'] and sp.isprime(prime) and prime < 2**31
    for key, path in [('generators', gp), ('module', mp)]:
        assert hashlib.sha256(path.read_bytes()).hexdigest() == four['input_files'][key] == seven['input_files'][key]
    gb, serial = cq.build_gb(4, prime)
    assert serial == four['QQ_groebner']
    ring = cq.Quotient(gb, prime)
    even, binding = cq.source_generators(gp, mp, ring)
    assert binding == four['input_binding'] == seven['input_binding']
    assert [g['word'] for g in even] == four['even_candidate_words'] == seven['even_candidate_words']

    source = {}
    for record in data['generators']:
        raw = {}
        for coefficient, monomial in record['terms']:
            key = tuple(monomial)
            assert key not in raw
            raw[key] = coefficient % prime
        assert record['name'] not in source
        source[record['name']] = raw

    def direct_product(left, right):
        product = {}
        for m, c in left.items():
            for n, v in right.items():
                key = tuple(a+b for a, b in zip(m, n))
                product[key] = (product.get(key, 0)+c*v) % prime
        return {m: c for m, c in product.items() if c}

    for generator in even:
        raw = {(0,)*15: 1}
        for name in generator['word']:
            raw = direct_product(raw, source[name])
        assert all(m[-1] % 2 == 0 for m in raw)
        mapped = {cq.enc(m[:-1]+(m[-1]//2,)): c for m, c in raw.items()}
        assert all((sum(cq.dec(m)[:6]), sum(cq.dec(m)[6:])) ==
                   (generator['d'], generator['e']) for m in mapped)
        assert ring.normal(mapped) == generator['poly']
    odd = []
    for record in data['generators']:
        if record['weight'] % 2 == 0:
            continue
        raw = source[record['name']]
        assert all(m[-1] % 2 == 1 for m in raw)
        mapped = {m[:-1]+((m[-1]-1)//2,): c for m, c in raw.items()}
        degrees = {(sum(m[:6]), sum(m[6:])) for m in mapped}
        assert len(degrees) == 1
        d, e = degrees.pop()
        assert 4*d+6*e+3 == record['weight']
        odd.append({'name': record['name'], 'd': d, 'e': e,
                    'poly': ring.normal({cq.enc(m): c for m, c in mapped.items()})})
    assert len(even) == 153 and len(odd) == 103
    assert [g['name'] for g in odd] == four['odd_candidate_names'] == seven['odd_candidate_names']
    equations = seven_source_equations()
    assert check_sources(equations) == seven['source_parameter_checks']
    specs = ((2, 0), (1, 1), (3, 0), (0, 2), (2, 1), (1, 2), (1, 3))
    extra = {}
    for i in range(4, 7):
        polynomial = sp.Poly(equations[i], *cq.variables, domain=sp.QQ)
        extra[i] = ring.normal({cq.enc(m): int(c.p)*pow(int(c.q), -1, prime) % prime
                                for m, c in polynomial.terms()})
    print({'phase': 'independent_candidates', 'even': len(even), 'odd': len(odd),
           'seconds': round(monotonic()-started, 3)}, flush=True)

    def characters(max_degree, width):
        table = [[0]*(width*max_degree+1) for _ in range(max_degree+1)]
        table[0][0] = 1
        for variable in range(width+1):
            for degree in range(1, max_degree+1):
                for index in range(variable, width*degree+1):
                    table[degree][index] += table[degree-1][index-variable]
        for degree, row in enumerate(table):
            assert sum(row) == comb(degree+width, width)
        return table

    left = characters(seven['max_weight']//4, 5)
    right = characters(seven['max_weight']//6, 8)

    @lru_cache(None)
    def odd_dimension(d, e):
        if d < 0 or e < 0 or d == e == 0:
            return 0
        target = d+2*e+1
        def coefficient(index):
            return right[e][index] if 0 <= index < len(right[e]) else 0
        answer = sum(value*(coefficient(target-i)-coefficient(target-1-i))
                     for i, value in enumerate(left[d]))
        assert answer >= 0
        return answer

    rational = rational_coefficients(seven['max_weight'])
    for k in range(1, seven['max_weight']+1, 2):
        assert sum(odd_dimension(d, (k-3-4*d)//6)
                   for d in range(max(0, (k-3)//4+1))
                   if (k-3-4*d) % 6 == 0) == rational[k]

    def dimension(prefix, d, e):
        result = 0
        for size in range(prefix+1):
            for subset in combinations(specs[:prefix], size):
                a, b = sum(x[0] for x in subset), sum(x[1] for x in subset)
                result += (-1)**size * odd_dimension(d-a, e-b)
                if size >= 3 and (a, b) == (d, e):
                    result += (-1)**(size-3)
        assert result >= 0
        return result

    @lru_cache(8192)
    def evaluate(oi, word):
        if not word:
            return odd[oi]['poly']
        return ring.mul(even[word[0]]['poly'], evaluate(oi, word[1:]))

    def check_word(record, d, e):
        oi, word = record['odd'], tuple(record['even'])
        assert isinstance(oi, int) and 0 <= oi < len(odd)
        assert all(isinstance(i, int) and 0 <= i < len(even) for i in word)
        assert (odd[oi]['d']+sum(even[i]['d'] for i in word),
                odd[oi]['e']+sum(even[i]['e'] for i in word)) == (d, e)
        return oi, word

    points = sorted(((d, e) for d in range(seven['max_weight']//4+1)
                     for e in range(seven['max_weight']//6+1)
                     if 59 <= 4*d+6*e+3 <= seven['max_weight'] and d+e <= seven['max_total']),
                    key=lambda p: (4*p[0]+6*p[1]+3, p[0]))
    assert [(r['d'], r['e']) for r in seven['rows']] == points
    input_words = {(row['d'], row['e']): {(w['odd'], tuple(w['even'])) for w in row['basis_words']}
                   for row in four['rows']}
    audited = []
    for row in seven['rows']:
        d, e, k = row['d'], row['e'], row['weight']
        assert k == 4*d+6*e+3 and k >= 59
        dim4, dim7 = dimension(4, d, e), dimension(7, d, e)
        dim_ideal = dim4-dim7
        assert 0 <= dim_ideal <= dim4
        assert row['four_dimension'] == dim4
        assert row['ideal_dimension'] == row['ideal_rank_mod_p'] == dim_ideal
        assert row['quotient_dimension'] == row['quotient_rank_mod_p'] == dim7
        assert row['actual_quotient_basis_certified']
        assert len(row['ideal_basis_products']) == len(row['ideal_pivot_monomials']) == dim_ideal
        assert len(row['basis_words']) == len(row['quotient_pivot_monomials']) == dim7
        columns = []
        for product in row['ideal_basis_products']:
            i = product['source_equation_index']
            assert i in extra
            a, b = specs[i]
            assert k-4*a-6*b > 27
            oi, word = check_word(product['coefficient_word'], d-a, e-b)
            assert (oi, word) in input_words[d-a, e-b]
            columns.append(ring.mul(extra[i], evaluate(oi, word)))
        for record in row['basis_words']:
            oi, word = check_word(record, d, e)
            assert (oi, word) in input_words[d, e]
            columns.append(evaluate(oi, word))
        pivots = [cq.enc(tuple(m)) for m in row['ideal_pivot_monomials']+row['quotient_pivot_monomials']]
        assert len(set(pivots)) == dim4
        matrix = [[column.get(m, 0) for column in columns] for m in pivots]
        determinant = determinant_mod(matrix, prime) if dim4 else 1
        assert determinant != 0
        audited.append({'d': d, 'e': e, 'weight': k, 'four_dimension': dim4,
                        'ideal_dimension': dim_ideal, 'quotient_dimension': dim7,
                        'determinant_mod_prime': determinant})
        print({'phase': 'augmented_minor', 'weight': k, 'd': d, 'e': e,
               'size': dim4, 'quotient_dimension': dim7,
               'seconds': round(monotonic()-started, 3)}, flush=True)
    global_proved = seven['max_weight'] == 135 and seven['max_total'] >= 28
    assert seven['global_odd_generation_proved'] == global_proved
    total4 = sum(r['four_dimension'] for r in audited)
    total7 = sum(r['quotient_dimension'] for r in audited)
    total_ideal = sum(r['ideal_dimension'] for r in audited)
    assert seven['total_four_dimension'] == total4
    assert seven['total_quotient_dimension'] == total7
    assert seven['total_ideal_dimension'] == total_ideal
    result = {
        'schema': 'e14-odd-seven-quotient-augmented-minors-v1', 'status': 'PASS',
        'field_prime': prime, 'min_weight': 59, 'max_weight': seven['max_weight'],
        'max_total': seven['max_total'], 'saved_blocks': len(audited),
        'all_augmented_minors_nonzero': True,
        'independent_original_c_candidates_reconstructed': True,
        'independent_character_and_Koszul_dimensions_verified': True,
        'total_four_dimension': total4, 'total_quotient_dimension': total7,
        'total_ideal_dimension': total_ideal,
        'global_odd_generation_proved': global_proved,
        'certificate_sha256': hashlib.sha256(cp.read_bytes()).hexdigest(),
        'arithmetic_backend': 'python-reference', 'rank_backend': 'numpy-row-elimination',
        'minor_determinants': audited, 'seconds': round(monotonic()-started, 3),
    }
    Path(args.output).write_text(json.dumps(result, indent=2)+'\n')
    print({key: value for key, value in result.items() if key != 'minor_determinants'}, flush=True)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input-four', required=True)
    parser.add_argument('--certificate', required=True)
    parser.add_argument('--generators', required=True)
    parser.add_argument('--module', required=True)
    parser.add_argument('--output', required=True)
    verify(parser.parse_args())
