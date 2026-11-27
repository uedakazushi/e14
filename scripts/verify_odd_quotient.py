#!/usr/bin/env python3
"""Check the saved odd source columns using independent inputs and minors.

The even candidates are multiplied in the original c polynomial ring and
then mapped by c**2=b8.  Each odd source is divided by its single c factor
before the same substitution.  Tuple-based division checks all candidate
normal forms independently of packed-monomial division.  Retained words
are evaluated afresh with the audited pure-Python quotient arithmetic,
and their saved square minors are checked by NumPy elimination, rather
than the production sparse rank routine (or optional native backend).

The quotient dimensions are recomputed with a variable-by-variable
character count and the corrected four-parameter Koszul Euler formula.
Low-degree rows certify only the source image; only rows above58 must
reach the full characteristic-zero quotient dimension.  The mathematical
comparison theorem and the previously established R<=58 are inputs.
"""
import argparse
from functools import lru_cache
import hashlib
import heapq
from itertools import combinations
import json
from math import comb
from pathlib import Path
from time import monotonic

import numpy as np
import sympy as sp

import compute_even_quotient as cq
from verify_hilbert_rational import rational_coefficients


def verify(args):
    started = monotonic()
    gp, mp, cp = map(Path, (args.generators, args.module, args.certificate))
    data = json.loads(gp.read_text())
    cert = json.loads(cp.read_text())
    prime = cert['field_prime']
    assert sp.isprime(prime) and prime < 2**31
    assert cert['schema'] == 'e14-odd-four-source-quotient-v1'
    assert cert['prefix'] == 4 and cert['complete']
    assert cert['previously_certified_R_bound'] == 58
    assert cert['source_comparison_injective_above_weight'] == 27
    assert 59 <= cert['max_weight'] <= 135 and cert['max_weight'] % 2 == 1
    assert 1 <= cert['max_total'] < 64
    assert cert['input_files'] == {
        'generators': hashlib.sha256(gp.read_bytes()).hexdigest(),
        'module': hashlib.sha256(mp.read_bytes()).hexdigest()}
    gb, serialized = cq.build_gb(4, prime)
    assert serialized == cert['QQ_groebner']
    ring = cq.Quotient(gb, prime)
    even, binding = cq.source_generators(gp, mp, ring)
    assert binding == cert['input_binding']
    assert [g['word'] for g in even] == cert['even_candidate_words']

    tuple_gb = []
    for equation in serialized:
        terms = {tuple(m): int(sp.Rational(c).p)*
                 pow(int(sp.Rational(c).q), -1, prime) % prime
                 for m, c in equation}
        lead = min(terms, key=lambda m: m[::-1])
        assert terms[lead] == 1
        tuple_gb.append((lead, {m: c for m, c in terms.items() if m != lead and c}))

    def tuple_normal(polynomial):
        todo = {m: c % prime for m, c in polynomial.items() if c % prime}
        queue = [m[::-1] for m in todo]
        heapq.heapify(queue)
        answer = {}
        while queue:
            monomial = heapq.heappop(queue)[::-1]
            coefficient = todo.pop(monomial, 0)
            if not coefficient:
                continue
            for lead, tail in tuple_gb:
                if all(x <= y for x, y in zip(lead, monomial)):
                    shift = tuple(y-x for x, y in zip(lead, monomial))
                    for term, scalar in tail.items():
                        key = tuple(x+y for x, y in zip(term, shift))
                        old = todo.get(key, 0)
                        new = (old-coefficient*scalar) % prime
                        if new:
                            if not old:
                                heapq.heappush(queue, key[::-1])
                            todo[key] = new
                        elif old:
                            del todo[key]
                    break
            else:
                answer[monomial] = coefficient
        return answer

    source = {}
    for record in data['generators']:
        terms = {}
        for coefficient, monomial in record['terms']:
            key = tuple(monomial)
            assert key not in terms, ('duplicate input term', record['name'])
            terms[key] = coefficient % prime
        assert record['name'] not in source
        source[record['name']] = terms

    def direct_product(left, right):
        product = {}
        for monomial, coefficient in left.items():
            for other, scalar in right.items():
                key = tuple(x+y for x, y in zip(monomial, other))
                product[key] = (product.get(key, 0)+coefficient*scalar) % prime
        return {m: c for m, c in product.items() if c}

    for generator in even:
        raw = {(0,)*15: 1}
        for name in generator['word']:
            raw = direct_product(raw, source[name])
        assert all(m[-1] % 2 == 0 for m in raw)
        mapped = {m[:-1]+(m[-1]//2,): c for m, c in raw.items()}
        assert all((sum(m[:6]), sum(m[6:])) == (generator['d'], generator['e'])
                   for m in mapped)
        expected = {cq.dec(m): c for m, c in generator['poly'].items()}
        assert tuple_normal(mapped) == expected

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
        reduced = tuple_normal(mapped)
        assert reduced == {cq.dec(m): c for m, c in
                           ring.normal({cq.enc(m): c for m, c in mapped.items()}).items()}
        odd.append({'name': record['name'], 'd': d, 'e': e,
                    'poly': {cq.enc(m): c for m, c in reduced.items()}})
    assert len(even) == 153 and len(odd) == 103
    assert [g['name'] for g in odd] == cert['odd_candidate_names']
    print({'phase': 'independent_candidates', 'even': len(even), 'odd': len(odd),
           'seconds': round(monotonic()-started, 2)}, flush=True)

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

    left = characters(cert['max_weight']//4, 5)
    right = characters(cert['max_weight']//6, 8)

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

    rational = rational_coefficients(cert['max_weight'])
    for k in range(1, cert['max_weight']+1, 2):
        assert sum(odd_dimension(d, (k-3-4*d)//6)
                   for d in range(max(0, (k-3)//4+1))
                   if (k-3-4*d) % 6 == 0) == rational[k]
    parameters = ((2, 0), (1, 1), (3, 0), (0, 2))

    def quotient_dimension(d, e):
        answer = 0
        for size in range(5):
            for subset in combinations(parameters, size):
                a, b = sum(z[0] for z in subset), sum(z[1] for z in subset)
                answer += (-1)**size*odd_dimension(d-a, e-b)
                if size >= 3 and (a, b) == (d, e):
                    answer += (-1)**(size-3)
        assert answer >= 0
        return answer

    @lru_cache(8192)
    def evaluate(odd_index, even_word):
        if not even_word:
            return odd[odd_index]['poly']
        return ring.mul(even[even_word[0]]['poly'],
                        evaluate(odd_index, even_word[1:]))

    def determinant_mod(matrix):
        array = np.array(matrix, dtype=np.int64)
        determinant = 1
        for j in range(len(array)):
            nonzero = np.flatnonzero(array[j:, j])
            assert len(nonzero), ('zero minor', j, len(array))
            r = j+int(nonzero[0])
            if r != j:
                array[[j, r]] = array[[r, j]]
                determinant = -determinant
            pivot = int(array[j, j])
            determinant = determinant*pivot % prime
            if j+1 < len(array):
                factor = array[j+1:, j]*pow(pivot, -1, prime) % prime
                array[j+1:, j:] = (array[j+1:, j:] - factor[:, None]*array[j, j:]) % prime
        return determinant % prime

    points = sorted(((d, e) for d in range(cert['max_weight']//4+1)
                     for e in range(cert['max_weight']//6+1)
                     if 4*d+6*e+3 <= cert['max_weight'] and d+e <= cert['max_total']),
                    key=lambda point: (4*point[0]+6*point[1]+3, point[0]))
    assert [(r['d'], r['e']) for r in cert['rows']] == points
    audited = []
    for row in cert['rows']:
        d, e, k, rank = row['d'], row['e'], row['weight'], row['source_image_rank']
        assert k == 4*d+6*e+3
        assert row['high_degree_comparison_applies'] == (k > 27)
        assert row['new_generation_test'] == (k > 58)
        assert row['quotient_dimension'] == quotient_dimension(d, e)
        assert rank <= row['quotient_dimension']
        if k > 58:
            assert rank == row['quotient_dimension']
        words = [(w['odd'], tuple(w['even'])) for w in row['basis_words']]
        assert len(words) == len(row['pivot_monomials']) == rank
        assert len(set(words)) == rank
        assert len(set(map(tuple, row['pivot_monomials']))) == rank
        for oi, word in words:
            assert isinstance(oi, int) and 0 <= oi < len(odd)
            assert all(isinstance(i, int) and 0 <= i < len(even) for i in word)
            assert (odd[oi]['d']+sum(even[i]['d'] for i in word),
                    odd[oi]['e']+sum(even[i]['e'] for i in word)) == (d, e)
        polynomials = [evaluate(oi, word) for oi, word in words]
        pivots = [cq.enc(tuple(m)) for m in row['pivot_monomials']]
        matrix = [[polynomial.get(m, 0) for polynomial in polynomials] for m in pivots]
        determinant = determinant_mod(matrix) if rank else 1
        assert determinant != 0
        audited.append({'d': d, 'e': e, 'weight': k, 'rank': rank,
                        'determinant_mod_prime': determinant})
        if k > 58:
            print({'phase': 'minor', 'weight': k, 'd': d, 'e': e, 'rank': rank,
                   'seconds': round(monotonic()-started, 2)}, flush=True)
    global_proved = cert['max_weight'] == 135 and cert['max_total'] >= 28
    assert cert['global_odd_generation_proved'] == global_proved
    result = {
        'status': 'PASS', 'field_prime': prime,
        'even_candidates_reconstructed': len(even), 'odd_sources_reconstructed': len(odd),
        'tuple_normal_forms_checked': len(even)+len(odd),
        'all_saved_pivot_minors_nonzero': True,
        'independent_character_and_Koszul_dimensions_verified': True,
        'saved_blocks': len(audited), 'saved_columns': sum(r['rank'] for r in audited),
        'new_nonzero_blocks_above_58': sum(r['weight'] > 58 and r['rank'] > 0 for r in audited),
        'new_columns_above_58': sum(r['rank'] for r in audited if r['weight'] > 58),
        'max_weight': cert['max_weight'], 'max_total': cert['max_total'],
        'certificate_sha256': hashlib.sha256(cp.read_bytes()).hexdigest(),
        'global_odd_generation_proved': global_proved,
        'minor_determinants': audited, 'seconds': monotonic()-started,
    }
    Path(args.output).write_text(json.dumps(result, indent=2)+'\n')
    print({k: v for k, v in result.items() if k != 'minor_determinants'}, flush=True)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--generators', required=True)
    parser.add_argument('--module', required=True)
    parser.add_argument('--certificate', required=True)
    parser.add_argument('--output', required=True)
    verify(parser.parse_args())
