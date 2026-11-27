#!/usr/bin/env python3
"""Independently replay even or odd direct finite-fiber generation certificates.

Reconstruct candidates in the original c-polynomial ring, rebuild every
recorded QQ model, and evaluate the saved actual words directly in each
model.  No producer DenseImageEchelon, FiberProducts, recursive basis images,
or earlier quotient certificate is used.  Only the saved pivot coordinates
are collected; their square minors are checked by the existing independent
NumPy determinant routine, with integer arithmetic throughout.

At odd weights <=58 the saved words are checked only for independence of
their evaluation images.  Their spanning is not assumed.  At higher odd
weights, and at every even weight, the exact Hilbert dimension is required
for a component to count as certified.  Partial certificates can be replayed
without upgrading their final deficient component to a basis.

QQ model construction is shared and its rational certification is rerun.
The optional --model-workers (1 by default, at most 3) parallelizes only
distinct QQ model reconstruction, using spawned processes and ordered,
bounded results.  All word evaluation and integer minors remain sequential.
The character counts use the independent variable-by-variable integer DP.
The local-cohomology, finite-bound, and known generation<=58 theorems remain
mathematical inputs, as stated in the manuscript.
"""

import argparse
from collections import Counter, deque
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from functools import lru_cache
import gzip
import hashlib
from itertools import combinations
import json
from multiprocessing import get_context
from pathlib import Path
import time

import numpy as np
import sympy as sp

from compute_boundary_module import derivative
from compute_even_module import generator_table_binding
from source_fiber_algebras import make_fiber, specialize_b0
from verify_hilbert_rational import rational_coefficients
from verify_odd_quotient_dimensions import independent_characters, SEVEN_BIDEGREES
from verify_odd_seven_quotient import determinant_mod
from verify_source_quotient import seven_source_equations


SCHEMAS = {
    'e14-even-seven-direct-fiber-generation-v1': False,
    'e14-odd-seven-direct-fiber-generation-v1': True,
}
ZERO = (0,)*15
B0_PARAMETER = {'a5': 2, 'b8': 0, 'b7': 1, 'b8_linear': 1}


def read_json(path):
    payload = Path(path).read_bytes()
    if payload[:2] == b'\x1f\x8b':
        payload = gzip.decompress(payload)
    return json.loads(payload), hashlib.sha256(payload).hexdigest()


def multiply_tuple(left, right):
    """Exact integer multiplication before c**2 is replaced by b8."""
    answer = {}
    for monomial, coefficient in left.items():
        for other, scalar in right.items():
            key = tuple(x+y for x, y in zip(monomial, other))
            answer[key] = answer.get(key, 0)+coefficient*scalar
    return {m: c for m, c in answer.items() if c}


def reconstruct_candidates(data, module):
    raw, weights = {}, {}
    for record in data['generators']:
        name, weight = record['name'], record['weight']
        assert name not in raw and isinstance(weight, int) and weight > 0
        polynomial, differential = {}, Counter()
        for coefficient, monomial in record['terms']:
            m = tuple(monomial)
            assert len(m) == 15 and all(isinstance(x, int) and 0 <= x < 64 for x in m)
            assert isinstance(coefficient, int) and m not in polynomial
            assert sum(x*y for x, y in zip(m, (4,)*6+(6,)*8+(3,))) == weight
            assert sum(x*y for x, y in zip(m, tuple(i-4 for i in range(6))+
                                         tuple(j-6 for j in range(8))+(1,))) == 0
            assert m[-1] % 2 == weight % 2
            polynomial[m] = coefficient
            for term, scalar in derivative(m).items():
                differential[term] += coefficient*scalar
        assert polynomial and not any(differential.values())
        raw[name], weights[name] = polynomial, weight

    def mapped(polynomial, parity, weight):
        assert all(m[-1] % 2 == parity for m in polynomial)
        source = {m[:-1]+((m[-1]-parity)//2,): c for m, c in polynomial.items() if c}
        degrees = {(sum(m[:6]), sum(m[6:])) for m in source}
        assert len(degrees) == 1
        d, e = degrees.pop()
        assert 4*d+6*e+3*parity == weight
        assert all(sum(x*y for x, y in zip(m, tuple(i-4 for i in range(6))+
                                             tuple(j-6 for j in range(9)))) == -parity
                   for m in source)
        return {'d': d, 'e': e, 'weight': weight, 'poly': source}

    even = []
    for row in module['algebra_indecomposable_rows']:
        for word in row['representatives']:
            assert word and all(name in raw for name in word)
            polynomial = {ZERO: 1}
            for name in word:
                polynomial = multiply_tuple(polynomial, raw[name])
            weight = sum(weights[name] for name in word)
            assert weight == row['weight'] and weight % 2 == 0
            even.append({'word': word, **mapped(polynomial, 0, weight)})
    odd = [{'name': record['name'],
            **mapped(raw[record['name']], 1, record['weight'])}
           for record in data['generators'] if record['weight'] % 2]
    assert len(even) == 153 and len(odd) == 103
    return even, odd


def check_parameter_witnesses(certificate, even):
    witnesses = certificate.get('parameter_membership_QQ')
    if witnesses is None:
        return 0
    assert len(witnesses) == 7
    variables = (*sp.symbols('a0:6'), *sp.symbols('b0:9'))
    for i, (witness, equation) in enumerate(zip(witnesses, seven_source_equations())):
        assert witness['source_equation_index'] == i
        assert witness['bidegree'] == list(SEVEN_BIDEGREES[i])
        answer = Counter()
        for term in witness['terms']:
            word = tuple(term['candidate_word'])
            assert all(isinstance(j, int) and 0 <= j < len(even) for j in word)
            assert (sum(even[j]['d'] for j in word), sum(even[j]['e'] for j in word)) == SEVEN_BIDEGREES[i]
            polynomial = {ZERO: 1}
            for j in word:
                polynomial = multiply_tuple(polynomial, even[j]['poly'])
            coefficient = Fraction(term['coefficient'])
            assert coefficient
            for monomial, scalar in polynomial.items():
                answer[monomial] += coefficient*scalar
        target = {m: Fraction(int(c.p), int(c.q))
                  for m, c in sp.Poly(equation, *variables, domain=sp.QQ).terms()}
        assert {m: c for m, c in answer.items() if c} == target
    return 7


def independent_hilbert(maximum, odd):
    """Variable-by-variable characters, followed by the exact Koszul Euler term."""
    left = independent_characters(maximum//4, 5)
    right = independent_characters(maximum//6, 8)

    @lru_cache(None)
    def raw(d, e):
        if d < 0 or e < 0 or (odd and d == e == 0):
            return 0
        target = d+2*e+int(odd)
        def coefficient(j):
            return right[e][j] if 0 <= j < len(right[e]) else 0
        result = sum(value*(coefficient(target-i)-coefficient(target-i-1))
                     for i, value in enumerate(left[d]))
        assert result >= 0
        return result

    rational = rational_coefficients(maximum)
    for weight in range(int(odd), maximum+1, 2):
        coefficient_weight = weight-3*int(odd)
        actual = sum(raw(d, (coefficient_weight-4*d)//6)
                     for d in range(coefficient_weight//4+1)
                     if (coefficient_weight-4*d) % 6 == 0)
        assert actual == rational[weight], (weight, actual, rational[weight])
    euler, correction = Counter(), Counter()
    for size in range(8):
        for subset in combinations(SEVEN_BIDEGREES, size):
            degree = sum(x[0] for x in subset), sum(x[1] for x in subset)
            euler[degree] += (-1)**size
            if odd and size >= 3:
                correction[degree] += (-1)**(size-3)

    @lru_cache(None)
    def quotient(d, e):
        value = sum(coefficient*raw(d-a, e-b) for (a, b), coefficient in euler.items())
        value += correction[d, e]
        assert value >= 0
        return value
    return quotient


def model_key(saved):
    """Canonical base-algebra key; b0 alone may vary without rebuilding QQ."""
    chart, parameters = saved['chart'], saved['parameters']
    assert chart in B0_PARAMETER and len(parameters) == 6
    normalized = [str(sp.Rational(q)) for q in parameters]
    assert normalized == parameters
    normalized[B0_PARAMETER[chart]] = None
    return chart, saved['jet_power'], tuple(normalized)


def rebuild_model_worker(specification):
    """Spawn-safe worker: certify one base and return only serializable data."""
    key, parameters, prime = specification
    chart, jet_power, _ = key
    fiber = make_fiber(chart, parameters, prime, jet_power)
    return key, fiber


def parallel_model_bases(specifications, workers):
    """Return bases in first-occurrence order with at most workers pending."""
    pending = deque()
    specifications = iter(specifications)
    with ProcessPoolExecutor(max_workers=workers,
                             mp_context=get_context('spawn')) as executor:
        def submit_next():
            specification = next(specifications, None)
            if specification is not None:
                pending.append((specification[0],
                                executor.submit(rebuild_model_worker, specification)))

        for _ in range(workers):
            submit_next()
        try:
            while pending:
                expected_key, future = pending.popleft()
                key, fiber = future.result()
                assert key == expected_key
                submit_next()
                yield key, fiber
        finally:
            for _, future in pending:
                future.cancel()


def rebuild_models(saved_models, prime, model_workers=1):
    """Rerun QQ once per base; preserve saved order and recheck every b0 image."""
    assert isinstance(model_workers, int) and 1 <= model_workers <= 3
    cache = {}
    proof_fields = (
        'chart', 'jet_power', 'parameters', 'dimension', 'variables',
        'standard_monomials', 'QQ_groebner_sha256', 'QQ_certificate',
        'QQ_source_equations_zero', 'denominators_units_mod_p', 'field_prime',
        'QQ_basis_polynomials', 'QQ_basis_terms', 'QQ_S_pairs',
        'QQ_S_pairs_reduced', 'QQ_S_pairs_product_criterion',
    )
    bases = None
    if model_workers > 1:
        specifications, seen = [], set()
        for saved in saved_models:
            key = model_key(saved)
            if key not in seen:
                seen.add(key)
                specifications.append((key, saved['parameters'], prime))
        bases = parallel_model_bases(specifications, model_workers)
    try:
        for saved in saved_models:
            chart, parameters = saved['chart'], saved['parameters']
            key = model_key(saved)
            if key not in cache:
                if bases is None:
                    cache[key] = make_fiber(chart, parameters, prime, saved['jet_power'])
                else:
                    returned_key, cache[key] = next(bases)
                    assert returned_key == key
            fiber = specialize_b0(cache[key], sp.Rational(parameters[B0_PARAMETER[chart]]), prime)
            info, _, _, unit = fiber
            for field in proof_fields:
                assert info[field] == saved[field], (chart, field, info[field], saved[field])
            if saved['QQ_certificate'] == 'commuting_multiplication_matrices':
                for field in ('QQ_commutators', 'QQ_cyclic_basis'):
                    assert info[field] == saved[field]
            assert len(unit) == saved['dimension'] and unit[0] == 1 and not np.any(unit[1:])
            yield fiber, len(cache)
        if bases is not None:
            assert next(bases, None) is None
    finally:
        if bases is not None:
            bases.close()


def word_evaluator(even, odd, fiber, prime):
    """Direct source-tuple and word evaluation, independent of producer image recursion."""
    _, source_matrices, tensor, unit = fiber
    dimension = len(unit)
    assert dimension*(prime-1)**2 < 2**63

    @lru_cache(None)
    def monomial_value(m):
        if not any(m):
            return unit
        i = next(j for j, value in enumerate(m) if value)
        lower = tuple(value-(i == j) for j, value in enumerate(m))
        return source_matrices[i] @ monomial_value(lower) % prime

    def polynomial_value(polynomial):
        result = np.zeros(dimension, dtype=np.int64)
        for monomial, coefficient in polynomial.items():
            result = (result+(coefficient % prime)*monomial_value(monomial)) % prime
        return result

    @lru_cache(None)
    def even_action(i):
        values = polynomial_value(even[i]['poly'])
        # Each tensor[j] is multiplication by the j-th cyclic monomial basis element.
        return np.tensordot(values, tensor, axes=1) % prime

    @lru_cache(None)
    def evaluate(odd_index, word):
        if word:
            return even_action(word[0]) @ evaluate(odd_index, word[1:]) % prime
        return unit if odd_index is None else polynomial_value(odd[odd_index]['poly'])

    def clear():
        evaluate.cache_clear()
        even_action.cache_clear()
        monomial_value.cache_clear()
    return evaluate, clear


def verify(args):
    started = time.monotonic()
    model_workers = getattr(args, 'model_workers', 1)
    assert isinstance(model_workers, int) and 1 <= model_workers <= 3
    data, generators_hash = read_json(args.generators)
    module, module_hash = read_json(args.module)
    certificate, certificate_hash = read_json(args.certificate)
    assert certificate['schema'] in SCHEMAS
    odd_mode = SCHEMAS[certificate['schema']]
    prime = certificate['field_prime']
    maximum, total = certificate['max_weight'], certificate['max_total']
    assert sp.isprime(prime) and 2 < prime < 65536 and certificate['prefix'] == 7
    assert maximum <= (135 if odd_mode else 136) and maximum >= (59 if odd_mode else 4)
    assert maximum % 2 == int(odd_mode) and 1 <= total <= (33 if odd_mode else 34)
    binding = generator_table_binding(data['generators'])
    assert data['generator_table_binding'] == module['generator_table_binding'] == binding
    assert certificate['input_binding'] == binding
    assert certificate['input_files'] == {'generators': generators_hash, 'module': module_hash}
    even, odd = reconstruct_candidates(data, module)
    if odd_mode:
        assert certificate['even_candidate_words'] == [g['word'] for g in even]
        assert certificate['even_candidate_bidegrees'] == [[g['d'], g['e']] for g in even]
        assert certificate['odd_candidate_names'] == [g['name'] for g in odd]
        assert certificate['odd_candidate_bidegrees'] == [[g['d'], g['e']] for g in odd]
        assert certificate['previously_certified_R_bound'] == 58
        assert certificate['low_rows_are_actual_quotient_bases'] is False
    else:
        assert certificate['candidate_words'] == [g['word'] for g in even]
        assert certificate['candidate_bidegrees'] == [[g['d'], g['e']] for g in even]
        assert certificate['unit_included_separately'] is True
    parameters_checked = check_parameter_witnesses(certificate, even)
    hilbert = independent_hilbert(maximum, odd_mode)
    points = sorted(((d, e) for d in range(total+1) for e in range(total+1-d)
                     if 4*d+6*e+3*int(odd_mode) <= maximum and (odd_mode or d+e)),
                    key=lambda point: (4*point[0]+6*point[1]+3*int(odd_mode), point[0]))
    rows = certificate['rows']
    assert [(row['d'], row['e']) for row in rows] == points[:len(rows)]
    assert len(rows) <= len(points)
    models = certificate['fibers']
    assert models and certificate['QQ_algebras_certified'] is True
    chart_counts = Counter(model['chart'] for model in models)
    for chart, count in certificate['family_counts'].items():
        assert chart_counts[chart] == count*(certificate['b7_b0_samples'] if chart == 'b7' else 1)
    width = sum(model['dimension'] for model in models)
    if 'source_coordinate_dimension' in certificate:
        assert certificate['source_coordinate_dimension'] == width
    jobs, deficient = [], []
    for row in rows:
        d, e = row['d'], row['e']
        weight = 4*d+6*e+3*int(odd_mode)
        expected = hilbert(d, e)
        rank = row['image_rank_mod_p'] if odd_mode else row['rank']
        assert row['weight' if odd_mode else 'k'] == weight
        assert row['quotient_dimension' if odd_mode else 'expected'] == expected
        assert isinstance(rank, int) and 0 <= rank <= expected
        assert len(row['basis_words']) == len(row['minor_rows']) == rank
        assert len(set(row['minor_rows'])) == rank
        assert all(isinstance(i, int) and 0 <= i < width for i in row['minor_rows'])
        words = []
        for record in row['basis_words']:
            oi, word = (record['odd'], tuple(record['even'])) if odd_mode else (None, tuple(record))
            assert all(isinstance(i, int) and 0 <= i < len(even) for i in word)
            assert word == tuple(sorted(word))
            if odd_mode:
                assert isinstance(oi, int) and 0 <= oi < len(odd)
            base = odd[oi] if odd_mode else {'d': 0, 'e': 0}
            assert (base['d']+sum(even[i]['d'] for i in word),
                    base['e']+sum(even[i]['e'] for i in word)) == (d, e)
            words.append((oi, word))
        assert len(set(words)) == rank
        target = not odd_mode or weight > 58
        if odd_mode:
            assert row['new_generation_test'] == target
            assert row['actual_quotient_basis_certified'] == (target and rank == expected)
        if target and rank < expected:
            deficient.append((d, e))
        jobs.append({'d': d, 'e': e, 'weight': weight, 'expected': expected, 'rank': rank,
                     'target': target, 'words': words, 'pivots': np.asarray(row['minor_rows']),
                     'matrix': np.empty((rank, rank), dtype=np.uint16),
                     'filled': np.zeros(rank, dtype=bool),
                     'saved_determinant': row['minor_determinant_mod_p']})
    assert not deficient or deficient == [(rows[-1]['d'], rows[-1]['e'])]
    complete = len(rows) == len(points) and not deficient
    if certificate.get('complete'):
        assert complete and certificate['all_target_ranks_attained']
    target_points = [point for point in points if not odd_mode or 4*point[0]+6*point[1]+3 > 58]
    if odd_mode:
        assert certificate['new_target_components'] == len(target_points)
        assert certificate['new_target_dimension'] == sum(hilbert(*point) for point in target_points)
    else:
        assert certificate['target_components_including_unit'] == len(points)+1
        assert certificate['target_dimension_including_unit'] == 1+sum(hilbert(*point) for point in points)
    print({'phase': 'independent_input_validation', 'parity': 'odd' if odd_mode else 'even',
           'rows': len(rows), 'scope_complete': complete, 'parameter_QQ_identities': parameters_checked,
           'seconds': round(time.monotonic()-started, 3)}, flush=True)

    offset, unique_algebras = 0, 0
    for number, (fiber, unique_algebras) in enumerate(rebuild_models(models, prime, model_workers), 1):
        dimension = fiber[0]['dimension']
        evaluate, clear = word_evaluator(even, odd, fiber, prime)
        entries = 0
        for job in jobs:
            locations = np.flatnonzero((job['pivots'] >= offset) & (job['pivots'] < offset+dimension))
            if not len(locations):
                continue
            local = job['pivots'][locations]-offset
            for j, word in enumerate(job['words']):
                job['matrix'][locations, j] = evaluate(*word)[local]
            assert not np.any(job['filled'][locations])
            job['filled'][locations] = True
            entries += len(locations)*job['rank']
        clear()
        offset += dimension
        print({'phase': 'direct_word_replay', 'model': number, 'models': len(models),
               'chart': fiber[0]['chart'], 'dimension': dimension, 'minor_entries': entries,
               'seconds': round(time.monotonic()-started, 3)}, flush=True)
    assert offset == width
    audited = []
    for job in jobs:
        assert np.all(job['filled'])
        assert max(1, job['rank'])*(prime-1)**2 < 2**63
        determinant = determinant_mod(job['matrix'], prime) if job['rank'] else 1
        assert determinant and determinant == job['saved_determinant'] % prime
        audited.append({key: job[key] for key in ('d', 'e', 'weight', 'rank', 'expected', 'target')})
        audited[-1]['determinant_mod_prime'] = determinant
        del job['matrix']
    global_scope = complete and maximum == (135 if odd_mode else 136) and total >= (28 if odd_mode else 29)
    if certificate.get('global_odd_generation_proved' if odd_mode else 'global_generation_proved'):
        assert global_scope
    result = {
        'schema': 'e14-direct-fiber-generation-independent-replay-v1', 'status': 'PASS',
        'parity': 'odd' if odd_mode else 'even', 'field_prime': prime,
        'max_weight': maximum, 'max_total': total, 'certificate_sha256': certificate_hash,
        'input_files': {'generators': generators_hash, 'module': module_hash},
        'input_binding': binding, 'candidate_polynomials_reconstructed_over_ZZ': {'even': 153, 'odd': 103},
        'parameter_membership_QQ_identities_checked': parameters_checked,
        'QQ_models_rebuilt_and_certified': len(models), 'distinct_QQ_algebras_recertified': unique_algebras,
        'all_QQ_model_hashes_matched': True, 'source_coordinate_dimension': width,
        'independent_integer_character_dimensions_checked': True,
        'word_evaluation': 'original-c reconstruction; tuple source evaluation; direct saved-word replay',
        'minor_backend': 'independent NumPy integer elimination',
        'producer_recursive_images_used': False, 'all_saved_minors_nonzero': True,
        'low_odd_image_spanning_assumed': False, 'saved_blocks': len(audited),
        'saved_words': sum(row['rank'] for row in audited),
        'scope_complete': complete, 'deficient_components': deficient,
        'certified_target_components': sum(row['target'] and row['rank'] == row['expected'] for row in audited),
        'certified_target_dimension': sum(row['rank'] for row in audited if row['target'] and row['rank'] == row['expected']),
        'constant_certified_separately': not odd_mode,
        'global_generation_criterion_verified': global_scope,
        'mathematical_dependencies': [
            'known generation through weight 58',
            'odd:finite-fiber-generation' if odd_mode else 'inv:finite-fiber-generation',
            'odd:seven-compressed-generation' if odd_mode else 'inv:compressed-even-generation',
        ],
        'minor_determinants': audited, 'seconds': round(time.monotonic()-started, 3),
    }
    Path(args.output).write_text(json.dumps(result, indent=2)+'\n')
    print({key: value for key, value in result.items() if key != 'minor_determinants'}, flush=True)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--generators', required=True)
    parser.add_argument('--module', required=True)
    parser.add_argument('--certificate', required=True)
    parser.add_argument('--output', required=True)
    parser.add_argument('--model-workers', type=int, choices=(1, 2, 3), default=1,
                        help='spawn workers for QQ model rebuild only (default: 1)')
    verify(parser.parse_args())
