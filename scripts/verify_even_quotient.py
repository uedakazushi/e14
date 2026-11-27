#!/usr/bin/env python3
"""Independently check source products and pivot minors of an even quotient certificate.

This complements compute_even_quotient.py with two different checks.  Every
candidate is multiplied in the original c polynomial ring before applying
c**2=b8, and tuple-based division independently checks its normal form.
Every saved generator word is then evaluated again; its saved square minor
is checked by NumPy elimination, independently of the production sparse
column-rank algorithm.  The latter evaluation reuses the audited production
quotient arithmetic.  Reaching the characteristic-zero Hilbert dimension
certifies generation only on the complete range recorded by the input.

QQ Groebner-basis coefficients must be integral at the chosen prime.
NumPy int64 arithmetic here requires a prime smaller than 2**31.
"""
import argparse
import json
import hashlib
import time
import heapq
from pathlib import Path
from functools import lru_cache

import numpy as np
import sympy as sp
import compute_even_quotient as cq


def verify(args):
    gp, mp, cp = map(Path, (args.generators, args.module, args.certificate))
    data = json.loads(gp.read_text())
    module = json.loads(mp.read_text())
    cert = json.loads(cp.read_text())
    prime = cert['field_prime']
    started = time.monotonic()
    assert sp.isprime(prime) and prime < 2**31  # int64 products cannot overflow
    assert cert['prefix'] == 4
    assert 8 <= cert['max_weight'] <= 136 and 1 <= cert['max_total'] <= 34
    assert cert['input_files'] == {'generators': hashlib.sha256(gp.read_bytes()).hexdigest(),
                                  'module': hashlib.sha256(mp.read_bytes()).hexdigest()}
    gb, serial = cq.build_gb(4, prime)
    assert serial == cert['QQ_groebner']
    ring = cq.Quotient(gb, prime)
    candidate, binding = cq.source_generators(gp, mp, ring)
    assert binding == cert['input_binding']
    assert [g['word'] for g in candidate] == cert['candidate_words']

    # Work directly with 15-tuple exponent vectors and their reversed order.
    tuple_gb = []
    for equation in serial:
        terms = {tuple(m): int(sp.Rational(c).p) *
                 pow(int(sp.Rational(c).q), -1, prime) % prime for m, c in equation}
        lead = min(terms, key=lambda m: m[::-1])
        assert terms[lead] == 1
        tuple_gb.append((lead, {m: c for m, c in terms.items() if m != lead and c}))

    def tuple_normal(polynomial):
        todo = {m: c % prime for m, c in polynomial.items() if c % prime}
        queue = [m[::-1] for m in todo]
        heapq.heapify(queue)
        out = {}
        while queue:
            m = heapq.heappop(queue)[::-1]
            coefficient = todo.pop(m, 0)
            if not coefficient:
                continue
            for lead, tail in tuple_gb:
                if all(a <= b for a, b in zip(lead, m)):
                    shift = tuple(b-a for a, b in zip(lead, m))
                    for n, scalar in tail.items():
                        mon = tuple(a+b for a, b in zip(n, shift))
                        old = todo.get(mon, 0)
                        new = (old-coefficient*scalar) % prime
                        if new:
                            if not old:
                                heapq.heappush(queue, mon[::-1])
                            todo[mon] = new
                        elif old:
                            del todo[mon]
                    break
            else:
                out[m] = coefficient
        return out

    source = {}
    max_exponent = 0
    for g in data['generators']:
        terms = {}
        for c, m in g['terms']:
            key = tuple(m)
            max_exponent = max(max_exponent, *m)
            assert key not in terms, ('duplicate input term', g['name'])
            terms[key] = c % prime
        source[g['name']] = terms

    def direct_product(left, right):
        answer = {}
        for m, c in left.items():
            for n, d in right.items():
                mon = tuple(a+b for a, b in zip(m, n))
                answer[mon] = (answer.get(mon, 0)+c*d) % prime
        return {m: c for m, c in answer.items() if c}

    for g in candidate:
        raw = {(0,)*15: 1}
        for name in g['word']:
            raw = direct_product(raw, source[name])
        assert all(m[-1] % 2 == 0 for m in raw)
        mapped = {m[:-1]+(m[-1]//2,): c for m, c in raw.items()}
        assert all((sum(m[:6]), sum(m[6:])) == (g['d'], g['e']) for m in mapped)
        expected = {cq.dec(m): c for m, c in g['poly'].items()}
        assert tuple_normal(mapped) == expected
    print({'phase': 'independent_candidates', 'count': len(candidate),
           'seconds': round(time.monotonic()-started, 2)}, flush=True)

    @lru_cache(None)
    def evaluate(word):
        if not word:
            return {0: 1}
        return ring.mul(candidate[word[0]]['poly'], evaluate(word[1:]))

    def determinant_mod(matrix):
        array = np.array(matrix, dtype=np.int64)
        det = 1
        n = len(array)
        for j in range(n):
            nonzero = np.flatnonzero(array[j:, j])
            assert len(nonzero), ('zero minor', j, n)
            r = j+int(nonzero[0])
            if r != j:
                array[[j, r]] = array[[r, j]]
                det = -det
            pivot = int(array[j, j])
            det = det*pivot % prime
            if j+1 < n:
                factor = array[j+1:, j] * pow(pivot, -1, prime) % prime
                array[j+1:, j:] = (array[j+1:, j:] - factor[:, None]*array[j, j:]) % prime
        return det % prime

    points = sorted([(d, e) for d in range(cert['max_weight']//4+1)
                     for e in range(cert['max_weight']//6+1)
                     if 4*d+6*e <= cert['max_weight']
                     and d+e <= cert['max_total'] and (d, e) != (0, 0)],
                    key=lambda x: (4*x[0]+6*x[1], x[0]))
    assert [(r['d'], r['e']) for r in cert['rows']] == points
    h = cq.quotient_hilbert(4)
    audited = []
    for row in cert['rows']:
        d, e, rank = row['d'], row['e'], row['rank_mod_p']
        assert rank == row['expected'] == h(d, e)
        assert len(row['basis_words']) == len(row['pivot_monomials']) == rank
        assert len(set(map(tuple, row['basis_words']))) == rank
        assert len(set(map(tuple, row['pivot_monomials']))) == rank
        for word in row['basis_words']:
            assert all(0 <= i < len(candidate) for i in word)
            assert (sum(candidate[i]['d'] for i in word),
                    sum(candidate[i]['e'] for i in word)) == (d, e)
        pivots = [cq.enc(tuple(m)) for m in row['pivot_monomials']]
        polynomials = [evaluate(tuple(w)) for w in row['basis_words']]
        assert sum(map(len, polynomials)) == row['source_terms']
        matrix = [[p.get(m, 0) for p in polynomials] for m in pivots]
        determinant = determinant_mod(matrix) if rank else 1
        assert determinant != 0
        audited.append({'d': d, 'e': e, 'rank': rank, 'determinant_mod_prime': determinant})
        if row['k'] >= 60:
            print({'phase': 'minor', 'k': row['k'], 'd': d, 'e': e, 'rank': rank,
                   'seconds': round(time.monotonic()-started, 2)}, flush=True)

    result = {'status': 'PASS', 'candidate_inputs_independently_reconstructed': len(candidate),
              'tuple_normal_forms_checked': len(candidate), 'saved_blocks': len(audited),
              'saved_basis_words': sum(r['rank'] for r in audited),
              'rank_including_constant': 1+sum(r['rank'] for r in audited),
              'maximum_input_c_or_coefficient_exponent': max_exponent,
              'all_saved_pivot_minors_nonzero': True, 'field_prime': prime,
              'rank_scope_max_weight': cert['max_weight'],
              'rank_scope_max_total': cert['max_total'],
              'global_generation_proved': (cert['max_weight'] == 136
                                           and cert['max_total'] >= 29),
              'minor_determinants': audited, 'seconds': time.monotonic()-started}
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
