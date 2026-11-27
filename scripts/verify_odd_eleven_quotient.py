#!/usr/bin/env python3
"""Independently certify actual odd eleven-parameter quotient bases.

Reconstruct all candidates in the original c-polynomial ring and use a
separate exponent-tuple division implementation for *every* polynomial
product.  The producer's packed/native arithmetic, sparse echelon, and
coordinate conversion are not used.  For each N7 bidegree, rebuild the
actual N4 ideal-plus-complement matrix and solve its transpose with NumPy
modular Gaussian elimination.  This simultaneously certifies its minor
and gives independently derived N7 quotient coordinates.

In each weight>=59, reconstruct the selected four additional-form products
and the saved quotient representatives.  A nonzero square N7 minor proves
their independence.  Independent character counts and the Koszul Euler
correction give the exact dimensions of N4 and N7,...,N11.  Counting the
independent ideal columns through each stage then certifies all four ranks.
The low-weight coefficient words need only be actual elements: their
spanning is not assumed, and no source-eleven comparison is used.

The four defining forms are regenerated from the shared mathematical
definitions and compared over QQ, with their relative coefficients intact.
If a certificate includes all multiplication columns (--keep-maps in the
producer), all those coordinates are compared as an additional check.
The source comparison, Koszul and generation-bound theorems, together
with the previously established generation of R<=58, are mathematical inputs.
"""
import argparse
from collections import Counter, defaultdict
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

from compute_boundary_module import derivative
from compute_even_module import generator_table_binding
from compute_even_quotient import build_gb, variables
from compute_eleven_quotient import four_additional_equations
from verify_hilbert_rational import rational_coefficients
from verify_source_quotient import check_sources, seven_source_equations


SPECS = ((2, 0), (1, 1), (3, 0), (0, 2), (2, 1), (1, 2), (1, 3))
WEIGHTS = (8, 10, 12, 12, 14, 16, 22, 18, 30, 36, 48)


class TupleQuotient:
    """Sparse exact arithmetic with ordinary 15-component exponent tuples."""
    def __init__(self, serialized, prime):
        self.p = prime
        self.gb = []
        for equation in serialized:
            terms = {tuple(m): self.scalar(sp.Rational(c)) for m, c in equation}
            lead = min(terms, key=lambda m: m[::-1])
            assert terms.pop(lead) == 1
            support = tuple((i, exponent) for i, exponent in enumerate(lead) if exponent)
            self.gb.append((lead, support, tuple((m, c) for m, c in terms.items() if c)))

    def scalar(self, value):
        value = sp.Rational(value)
        return int(value.p) * pow(int(value.q), -1, self.p) % self.p

    def normal(self, polynomial):
        work = {m: c % self.p for m, c in polynomial.items() if c % self.p}
        queue = [m[::-1] for m in work]
        heapq.heapify(queue)
        result = {}
        while queue:
            monomial = heapq.heappop(queue)[::-1]
            coefficient = work.pop(monomial, 0)
            if not coefficient:
                continue
            for lead, support, tail in self.gb:
                if all(monomial[i] >= exponent for i, exponent in support):
                    shift = tuple(x-y for x, y in zip(monomial, lead))
                    for term, scalar in tail:
                        key = tuple(x+y for x, y in zip(term, shift))
                        old = work.get(key, 0)
                        value = (old-coefficient*scalar) % self.p
                        if value:
                            if not old:
                                heapq.heappush(queue, key[::-1])
                            work[key] = value
                        elif old:
                            del work[key]
                    break
            else:
                result[monomial] = coefficient
        return result

    def raw_product(self, left, right):
        result = {}
        for monomial, coefficient in left.items():
            for other, scalar in right.items():
                key = tuple(x+y for x, y in zip(monomial, other))
                result[key] = (result.get(key, 0)+coefficient*scalar) % self.p
        return {m: c for m, c in result.items() if c}

    def mul(self, left, right):
        return self.normal(self.raw_product(left, right))


def solve_mod(matrix, right, prime):
    """Solve A X=B over F_p; return X and det(A), without producer code."""
    matrix = np.asarray(matrix, dtype=np.int64)
    right = np.asarray(right, dtype=np.int64)
    n = matrix.shape[0]
    assert matrix.shape == (n, n) and right.shape[0] == n
    assert n * (prime-1)**2 < 2**63
    work = np.concatenate((matrix, right), axis=1)
    determinant = 1
    for j in range(n):
        nonzero = np.flatnonzero(work[j:, j])
        assert len(nonzero), ('singular minor', j, n)
        pivot_row = j+int(nonzero[0])
        if pivot_row != j:
            work[[j, pivot_row]] = work[[pivot_row, j]]
            determinant = -determinant
        pivot = int(work[j, j])
        determinant = determinant*pivot % prime
        if j+1 < n:
            factors = work[j+1:, j]*pow(pivot, -1, prime) % prime
            work[j+1:, j:] = (work[j+1:, j:]-factors[:, None]*work[j, j:]) % prime
    solution = np.zeros_like(right)
    for j in range(n-1, -1, -1):
        value = (work[j, n:]-work[j, j+1:n] @ solution[j+1:]) % prime
        solution[j] = value*pow(int(work[j, j]), -1, prime) % prime
    assert np.array_equal(matrix @ solution % prime, right % prime)
    return solution, determinant % prime


def dimensions(max_weight):
    def characters(limit, width):
        table = [[0]*(width*limit+1) for _ in range(limit+1)]
        table[0][0] = 1
        for variable in range(width+1):
            for degree in range(1, limit+1):
                for index in range(variable, width*degree+1):
                    table[degree][index] += table[degree-1][index-variable]
        assert all(sum(row) == comb(degree+width, width) for degree, row in enumerate(table))
        return table

    left, right = characters(max_weight//4, 5), characters(max_weight//6, 8)

    @lru_cache(None)
    def odd(d, e):
        if d < 0 or e < 0 or d == e == 0:
            return 0
        target = d+2*e+1
        def coefficient(index):
            return right[e][index] if 0 <= index < len(right[e]) else 0
        answer = sum(value*(coefficient(target-i)-coefficient(target-1-i))
                     for i, value in enumerate(left[d]))
        assert answer >= 0
        return answer

    @lru_cache(None)
    def bigraded(prefix, d, e):
        answer = 0
        for size in range(prefix+1):
            for subset in combinations(SPECS[:prefix], size):
                a, b = sum(x[0] for x in subset), sum(x[1] for x in subset)
                answer += (-1)**size*odd(d-a, e-b)
                if size >= 3 and (a, b) == (d, e):
                    answer += (-1)**(size-3)
        assert answer >= 0
        return answer

    coefficients = [0]*(max_weight+1)
    for k in range(3, max_weight+1, 2):
        coefficients[k] = sum(odd(d, (k-3-4*d)//6) for d in range((k-3)//4+1)
                              if (k-3-4*d) % 6 == 0)
    rational = rational_coefficients(max_weight)
    assert all(coefficients[k] == rational[k] for k in range(1, max_weight+1, 2))
    weighted = {}
    for prefix in (4, 7, 8, 9, 10, 11):
        result = coefficients[:]
        for weight in WEIGHTS[:prefix]:
            result = [value-(result[k-weight] if k >= weight else 0)
                      for k, value in enumerate(result)]
        for size in range(3, prefix+1):
            for subset in combinations(WEIGHTS[:prefix], size):
                weight = 3+sum(subset)
                if weight <= max_weight:
                    result[weight] += (-1)**(size-3)
        assert all(value >= 0 for value in result)
        weighted[prefix] = result
    return bigraded, weighted


def verify(args):
    started = monotonic()
    gp, mp, fp, spath, cp = map(Path, (args.generators, args.module, args.input_four,
                                     args.input_seven, args.certificate))
    data, module, four, seven, eleven = [json.loads(path.read_text())
                                       for path in (gp, mp, fp, spath, cp)]
    digests = {name: hashlib.sha256(path.read_bytes()).hexdigest() for name, path in
               [('generators', gp), ('module', mp), ('four', fp), ('seven', spath), ('eleven', cp)]}
    assert four['schema'] == 'e14-odd-four-source-quotient-v1'
    assert seven['schema'] == 'e14-odd-seven-quotient-from-four-v1'
    assert eleven['schema'] == 'e14-odd-eleven-quotient-from-seven-v1'
    assert all(certificate['complete'] for certificate in (four, seven, eleven))
    assert four['prefix'] == 4 and seven['prefix'] == 7
    assert seven['source_groebner_prefix'] == 4
    assert four['source_comparison_injective_above_weight'] == 27
    assert seven['four_source_comparison_injective_above_weight'] == 27
    assert all(certificate['previously_certified_R_bound'] == 58 for certificate in (four, seven, eleven))
    assert seven['min_weight'] == eleven['min_weight'] == 59
    maximum = eleven['max_weight']
    assert 59 <= maximum <= seven['max_weight'] <= four['max_weight'] <= 135
    assert all(certificate['max_weight'] % 2 == 1 for certificate in (four, seven, eleven))
    assert four['max_total'] == seven['max_total'] == eleven['max_total']
    assert (maximum-3)//4 <= four['max_total'] < 64
    assert seven['input_four_sha256'] == eleven['input_four_sha256'] == digests['four']
    assert eleven['input_seven_sha256'] == digests['seven']
    binding = generator_table_binding(data['generators'])
    assert binding == module['generator_table_binding']
    for certificate in (four, seven, eleven):
        assert certificate['input_files'] == {key: digests[key] for key in ('generators', 'module')}
        assert certificate['input_binding'] == binding
    prime = eleven['field_prime']
    assert prime == four['field_prime'] == seven['field_prime'] and sp.isprime(prime)
    assert prime < 2**31
    _, serialized = build_gb(4, prime)
    assert serialized == four['QQ_groebner']
    ring = TupleQuotient(serialized, prime)
    source = {}
    for record in data['generators']:
        raw, derivative_terms = {}, Counter()
        for coefficient, monomial in record['terms']:
            m = tuple(monomial)
            assert len(m) == 15 and all(isinstance(x, int) and 0 <= x < 64 for x in m)
            assert isinstance(coefficient, int) and m not in raw
            assert sum(x*y for x, y in zip(m, (4,)*6+(6,)*8+(3,))) == record['weight']
            assert sum(x*y for x, y in zip(m, tuple(i-4 for i in range(6))+
                                          tuple(j-6 for j in range(8))+(1,))) == 0
            assert m[-1] % 2 == record['weight'] % 2
            raw[m] = coefficient % prime
            for term, scalar in derivative(m).items():
                derivative_terms[term] += coefficient*scalar
        assert not any(derivative_terms.values()) and record['name'] not in source
        source[record['name']] = raw
    even = []
    for row in module['algebra_indecomposable_rows']:
        for word in row['representatives']:
            raw = {(0,)*15: 1}
            for name in word:
                raw = ring.raw_product(raw, source[name])
            assert all(m[-1] % 2 == 0 for m in raw)
            mapped = {m[:-1]+(m[-1]//2,): c for m, c in raw.items()}
            degrees = {(sum(m[:6]), sum(m[6:])) for m in mapped}
            assert len(degrees) == 1
            d, e = degrees.pop()
            assert 4*d+6*e == row['weight']
            even.append({'word': word, 'd': d, 'e': e, 'poly': ring.normal(mapped)})
    odd = []
    for record in data['generators']:
        if record['weight'] % 2:
            mapped = {m[:-1]+((m[-1]-1)//2,): c for m, c in source[record['name']].items()}
            degrees = {(sum(m[:6]), sum(m[6:])) for m in mapped}
            assert len(degrees) == 1
            d, e = degrees.pop()
            assert 4*d+6*e+3 == record['weight']
            odd.append({'name': record['name'], 'd': d, 'e': e, 'poly': ring.normal(mapped)})
    assert len(even) == 153 and len(odd) == 103
    for certificate in (four, seven):
        assert certificate['even_candidate_words'] == [g['word'] for g in even]
        assert certificate['odd_candidate_names'] == [g['name'] for g in odd]
    equations = seven_source_equations()
    assert check_sources(equations) == seven['source_parameter_checks']
    extra = {}
    for i, equation in enumerate(equations):
        polynomial = ring.normal({m: ring.scalar(c) for m, c in sp.Poly(equation, *variables).terms()})
        if i < 4:
            assert not polynomial
        else:
            extra[i] = polynomial
    forms, form_serial = [], []
    for name, weight, pieces in four_additional_equations():
        forms.append((name, weight, {point: ring.normal({m: ring.scalar(c) for m, c in polynomial.items()})
                                     for point, polynomial in pieces.items()}))
        form_serial.append({'name': name, 'weight': weight, 'pieces': [
            {'bidegree': list(point), 'terms': [[list(m), str(c)] for m, c in sorted(polynomial.items())]}
            for point, polynomial in sorted(pieces.items())]})
    assert form_serial == eleven['four_exact_forms']
    assert [f[1] for f in forms] == list(WEIGHTS[7:])
    bigraded, hilbert = dimensions(maximum)
    print({'phase': 'independent_inputs', 'even': len(even), 'odd': len(odd),
           'seconds': round(monotonic()-started, 3)}, flush=True)

    def read_word(record, point):
        oi, word = record['odd'], tuple(record['even'])
        assert isinstance(oi, int) and 0 <= oi < len(odd)
        assert all(isinstance(i, int) and 0 <= i < len(even) for i in word)
        assert (odd[oi]['d']+sum(even[i]['d'] for i in word),
                odd[oi]['e']+sum(even[i]['e'] for i in word)) == point
        return oi, word

    @lru_cache(8192)
    def evaluate(oi, word):
        if not word:
            return odd[oi]['poly']
        return ring.mul(even[word[0]]['poly'], evaluate(oi, word[1:]))

    four_rows = {(r['d'], r['e']): r for r in four['rows']}
    seven_rows = {(r['d'], r['e']): r for r in seven['rows']}
    assert len(four_rows) == len(four['rows']) and len(seven_rows) == len(seven['rows'])
    points = [(d, e) for d in range((maximum-3)//4+1) for e in range((maximum-3)//6+1)
              if 59 <= 4*d+6*e+3 <= maximum]
    points.sort(key=lambda p: (4*p[0]+6*p[1]+3, p[0]))
    assert [p for p in seven_rows if 4*p[0]+6*p[1]+3 <= maximum] == points
    by_weight = defaultdict(list)
    for point in points:
        by_weight[4*point[0]+6*point[1]+3].append(point)
    source_minors, audited, checked_maps = [], [], 0

    for row in eleven['rows']:
        k = row['weight']
        assert k in range(59, maximum+1, 2)
        tick = monotonic()
        coordinate_maps, labels = {}, []
        total4 = 0
        for d, e in by_weight[k]:
            block = seven_rows[d, e]
            dim4, dim7 = bigraded(4, d, e), bigraded(7, d, e)
            total4 += dim4
            assert block['weight'] == k and block['actual_quotient_basis_certified']
            assert block['four_dimension'] == dim4
            assert block['quotient_dimension'] == block['quotient_rank_mod_p'] == dim7
            assert block['ideal_dimension'] == block['ideal_rank_mod_p'] == dim4-dim7
            assert len(block['ideal_basis_products']) == len(block['ideal_pivot_monomials']) == dim4-dim7
            assert len(block['basis_words']) == len(block['quotient_pivot_monomials']) == dim7
            columns = []
            for product in block['ideal_basis_products']:
                i = product['source_equation_index']
                assert i in extra
                fd, fe = SPECS[i]
                oi, word = read_word(product['coefficient_word'], (d-fd, e-fe))
                columns.append(ring.mul(extra[i], evaluate(oi, word)))
            for j, record in enumerate(block['basis_words']):
                columns.append(evaluate(*read_word(record, (d, e))))
                labels.append((d, e, j))
            pivots = [tuple(m) for m in block['ideal_pivot_monomials']+block['quotient_pivot_monomials']]
            assert len(set(pivots)) == dim4
            matrix = np.array([[column.get(m, 0) for column in columns] for m in pivots],
                              dtype=np.int64).reshape((dim4, dim4))
            right = np.zeros((dim4, dim7), dtype=np.int64)
            right[dim4-dim7:] = np.eye(dim7, dtype=np.int64)
            solved, determinant = solve_mod(matrix.T, right, prime)
            coordinate_maps[d, e] = (pivots, solved.T)
            source_minors.append({'d': d, 'e': e, 'weight': k, 'four_dimension': dim4,
                                  'seven_dimension': dim7, 'determinant_mod_prime': determinant})
        size = len(labels)
        assert total4 == hilbert[4][k] and size == hilbert[7][k] == row['seven_dimension']
        assert row['eleven_dimension'] == hilbert[11][k]
        index = {label: j for j, label in enumerate(labels)}
        offsets = {point: next((j for j, label in enumerate(labels) if label[:2] == point), 0)
                   for point in by_weight[k]}

        @lru_cache(None)
        def product_column(form_index, source_quotient, label):
            assert isinstance(form_index, int) and 0 <= form_index < 4
            name, weight, pieces = forms[form_index]
            d, e, j = label
            assert 4*d+6*e+3 == k-weight
            expected_source = 7 if k-weight >= 59 else 4
            assert source_quotient == expected_source
            source_rows = seven_rows if expected_source == 7 else four_rows
            records = source_rows[d, e]['basis_words']
            assert isinstance(j, int) and 0 <= j < len(records)
            oi, word = read_word(records[j], (d, e))
            result = np.zeros(size, dtype=np.int64)
            for (fd, fe), polynomial in pieces.items():
                target = (d+fd, e+fe)
                pivots, transform = coordinate_maps[target]
                value = ring.mul(polynomial, evaluate(oi, word))
                vector = np.array([value.get(m, 0) for m in pivots], dtype=np.int64)
                coordinates = transform @ vector % prime
                start = offsets[target]
                result[start:start+len(coordinates)] = (result[start:start+len(coordinates)]+coordinates) % prime
            return result

        ideal = row['ideal_basis_products']
        assert len(ideal) == len(row['ideal_pivots']) == size-hilbert[11][k]
        assert [p['form'] for p in ideal] == sorted(p['form'] for p in ideal)
        columns = [product_column(p['form'], p['source_quotient'], tuple(p['source'])) for p in ideal]
        assert len(row['stages']) == 4
        for stage, saved in enumerate(row['stages']):
            count = sum(p['form'] <= stage for p in ideal)
            assert saved['last_form'] == forms[stage][0]
            assert saved['ideal_rank'] == count == size-hilbert[8+stage][k]
            assert saved['quotient_dimension'] == hilbert[8+stage][k]
            assert saved['products_tested'] >= sum(p['form'] == stage for p in ideal)
        assert len(row['basis_words']) == len(row['quotient_pivots']) == hilbert[11][k]
        for selected in row['basis_words']:
            label = tuple(selected['seven_basis'])
            assert label in index
            d, e, j = label
            assert selected['word'] == seven_rows[d, e]['basis_words'][j]
            oi, word = read_word(selected['word'], (d, e))
            pivots, transform = coordinate_maps[d, e]
            value = evaluate(oi, word)
            coordinates = transform @ np.array([value.get(m, 0) for m in pivots], dtype=np.int64) % prime
            unit = np.zeros(len(coordinates), dtype=np.int64)
            unit[j] = 1
            assert np.array_equal(coordinates, unit)
            column = np.zeros(size, dtype=np.int64)
            column[index[label]] = 1
            columns.append(column)
        assert len(columns) == size
        assert sorted(row['ideal_pivots']+row['quotient_pivots']) == list(range(size))
        matrix = np.column_stack(columns)
        _, determinant = solve_mod(matrix, np.zeros((size, 0), dtype=np.int64), prime)
        maps = row.get('multiplication_columns')
        if maps is not None:
            assert len(maps) == sum(s['products_tested'] for s in row['stages'])
            for saved in maps:
                actual = product_column(saved['form'], saved['source_quotient'], tuple(saved['source']))
                expected = [[int(j), int(actual[j])] for j in np.flatnonzero(actual)]
                assert saved['coordinates'] == expected
                checked_maps += 1
        audited.append({'weight': k, 'four_dimension': total4, 'seven_dimension': size,
                        'ideal_dimension': len(ideal), 'eleven_dimension': hilbert[11][k],
                        'stage_dimensions': [hilbert[s][k] for s in range(8, 12)],
                        'determinant_mod_prime': determinant,
                        'multiplication_columns_compared': len(maps) if maps is not None else 0})
        print({'phase': 'independent_eleven_minor', **audited[-1],
               'seconds': round(monotonic()-tick, 3), 'elapsed': round(monotonic()-started, 3)}, flush=True)
        product_column.cache_clear()
    assert [r['weight'] for r in audited] == list(range(59, maximum+1, 2))
    assert eleven['replayed_source_blocks'] == len(source_minors)
    assert eleven['total_seven_dimension'] == sum(r['seven_dimension'] for r in audited)
    assert eleven['total_eleven_dimension'] == sum(r['eleven_dimension'] for r in audited)
    assert eleven['global_odd_generation_proved'] == (maximum == 135)
    result = {
        'schema': 'e14-odd-eleven-independent-minors-v1', 'status': 'PASS',
        'field_prime': prime, 'min_weight': 59, 'max_weight': maximum,
        'max_total': eleven['max_total'], 'input_sha256': digests,
        'independent_original_c_candidates_reconstructed': {'even': len(even), 'odd': len(odd)},
        'normal_form_backend': 'independent-exponent-tuples-for-all-products',
        'coordinate_and_rank_backend': 'numpy-modular-gaussian-elimination',
        'independent_character_and_Koszul_dimensions_verified': True,
        'exact_relative_form_normalizations_verified': True,
        'all_source_and_quotient_minors_nonzero': True,
        'saved_weights': len(audited), 'saved_source_blocks': len(source_minors),
        'stage_ranks_verified': 4*len(audited),
        'total_four_dimension': sum(r['four_dimension'] for r in audited),
        'total_seven_dimension': sum(r['seven_dimension'] for r in audited),
        'total_ideal_dimension': sum(r['ideal_dimension'] for r in audited),
        'total_eleven_dimension': sum(r['eleven_dimension'] for r in audited),
        'all_saved_multiplication_columns_compared': checked_maps,
        'global_odd_generation_proved': maximum == 135,
        'source_minor_determinants': source_minors, 'quotient_minor_determinants': audited,
        'seconds': round(monotonic()-started, 3),
    }
    Path(args.output).write_text(json.dumps(result, indent=2)+'\n')
    print({key: value for key, value in result.items()
           if key not in ('source_minor_determinants', 'quotient_minor_determinants')}, flush=True)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--generators', required=True)
    parser.add_argument('--module', required=True)
    parser.add_argument('--input-four', required=True)
    parser.add_argument('--input-seven', required=True)
    parser.add_argument('--certificate', required=True)
    parser.add_argument('--output', required=True)
    verify(parser.parse_args())
