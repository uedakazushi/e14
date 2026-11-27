#!/usr/bin/env python3
"""Exact relations for the 28-generator pure-octic module over eight parameters.

The polynomial parameter ring is formal: its eight variables need not be
algebraically independent after mapping to the octic source.  Relations are
computed over QQ, with primitive integral coordinates in the original eight
K parameters and the original 28 representative words.  Source computation
uses the faithful b8=1,b7=0 chart, with b4 free.  Homogeneous D-invariant source
polynomials vanish identically if their restriction to this chart vanishes:
translate b7 to zero on b8!=0, then rescale all octic coefficients by b8.

Requires python-flint 0.9.0 for practical polynomial and exact kernel work.
A nonzero determinant at one formal P8 point proves that the displayed
square relation matrix is injective.  An exact rational Hilbert-series
identity, derived from the three inner constant-term poles, then proves
that its cokernel is the entire pure-octic ring.  The known global P23
generation certificate supplies the surjection from the 28 representatives.
"""

import argparse
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from math import gcd, lcm
from pathlib import Path
import random
import time

import numpy as np
from flint import fmpq, fmpq_mpoly_ctx, fmpz_mat, fmpz_mpoly_ctx
from sympy import cancel, isprime, prod, symbols

from compute_even_parameter_quotient import read_json, source_nullcone_parameters
from compute_even_fiber_generation import DenseImageEchelon, determinant_mod, write_certificate
from verify_fiber_generation import multiply_tuple
from verify_odd_quotient_dimensions import independent_characters
from verify_parity_completion import even_bigraded_dimension


PARAMETER_INDICES = tuple(range(4, 12))
EXPECTED_RELATION_DEGREES = {13: 3, 14: 5, 15: 5, 16: 5, 17: 4, 18: 3, 19: 2, 20: 1}
SOURCE_CONTEXT = fmpz_mpoly_ctx.get(tuple('b'+str(i) for i in range(7)))
RATIONAL_CONTEXT = fmpq_mpoly_ctx.get(tuple('b'+str(i) for i in range(7)))


def rational(value):
    return Fraction(int(value.numerator), int(value.denominator))


def source_check(polynomial, degree):
    derivative = Counter()
    for monomial, coefficient in polynomial.items():
        assert len(monomial) == 9 and sum(monomial) == degree
        assert sum((i-6)*n for i, n in enumerate(monomial)) == 0
        for i in range(8):
            if monomial[i]:
                target = list(monomial)
                target[i] -= 1
                target[i+1] += 1
                derivative[tuple(target)] += coefficient*monomial[i]*(i+1)
    assert not any(derivative.values())


def primitive_chart(polynomial):
    """Return s*f|chart integral primitive, with the exact multiplier s."""
    image = Counter()
    for monomial, coefficient in polynomial.items():
        if not monomial[7]:
            image[monomial[:7]] += Fraction(coefficient)
    image = {m: c for m, c in image.items() if c}
    assert image
    denominator = lcm(*(c.denominator for c in image.values()))
    integral = {m: int(c*denominator) for m, c in image.items()}
    content = gcd(*integral.values())
    assert content > 0
    return SOURCE_CONTEXT.from_dict({m: c//content for m, c in integral.items()}), Fraction(denominator, content)


def reconstruct_inputs(data, certificate):
    assert certificate['global_P23_minimality_proved']
    assert certificate['minimal_P23_generator_count_QQ_if_proved'] == 214
    raw = {record['name']: {tuple(m[6:]): int(c) for c, m in record['terms']}
           for record in data['generators'] if all(not any(m[:6]) for c, m in record['terms'])}
    representatives = [{'R_word': row['R_word'], 'e': row['e'], 'weight': row['k']}
                       for row in certificate['low_QQ_module_representatives'] if row['d'] == 0]
    for row in certificate['rows']:
        if row['d'] or row['k'] <= 58:
            continue
        for word in row['quotient_spanning_words']:
            expanded = [name for index in word for name in certificate['candidate_words'][index]]
            representatives.append({'R_word': expanded, 'e': row['e'], 'weight': row['k']})
    assert len(representatives) == 28
    values = []
    for representative in representatives:
        polynomial = {(0,)*9: 1}
        for name in representative['R_word']:
            polynomial = multiply_tuple(polynomial, raw[name])
        source = Counter()
        for monomial, coefficient in polynomial.items():
            assert monomial[-1] % 2 == 0
            source[monomial[:-1]+(monomial[-1]//2,)] += coefficient
        source = {m: c for m, c in source.items() if c}
        source_check(source, representative['e'])
        value, multiplier = primitive_chart(source)
        values.append(value)
        representative['primitive_multiplier'] = str(multiplier)
        representative['source_terms'] = len(source)
        representative['chart_terms'] = len(value.to_dict())
    parameters, parameter_values = [], []
    original = source_nullcone_parameters()
    for index in PARAMETER_INDICES:
        record = original[index]
        assert record['d'] == 0
        source = {tuple(m[6:]): Fraction(int(c.p), int(c.q)) for m, c in record['terms']}
        source_check(source, record['e'])
        value, multiplier = primitive_chart(source)
        parameter_values.append(value)
        parameters.append({'name': record['name'], 'P23_index': index, 'e': record['e'],
                           'weight': record['k'], 'primitive_multiplier': str(multiplier),
                           'source_terms': [[str(c), list(m)] for m, c in sorted(source.items())]})
    assert [p['e'] for p in parameters] == [2, 3, 4, 5, 5, 6, 7, 7]
    return representatives, values, parameters, parameter_values


def hilbert_inventory(representatives, parameters, maximum=50):
    characters = independent_characters(maximum, 8)
    dimensions = [row[2*e]-(row[2*e-1] if e else 0) for e, row in enumerate(characters)]
    assert dimensions == [even_bigraded_dimension(0, e) for e in range(maximum+1)]
    numerator = dimensions[:]
    for parameter in parameters:
        d = parameter['e']
        numerator = [numerator[i]-(numerator[i-d] if i >= d else 0) for i in range(maximum+1)]
    beta0 = Counter(r['e'] for r in representatives)
    beta1 = {i: beta0[i]-value for i, value in enumerate(numerator) if beta0[i]-value}
    assert beta1 == EXPECTED_RELATION_DEGREES and sum(beta1.values()) == 28
    q = symbols('q')
    # CT (1-z) prod_{r=-2}^6 (1-q*z^r)^(-1).  The pole z=q
    # contributes the second term; the pair z=+/-sqrt(q) contributes
    # the first.  This is a rational identity, not series interpolation.
    hilbert = ((1+q**4+q**5+q**6)
               / ((1-q)*(1-q**2)*(1-q**3)**2*(1-q**4)*(1-q**5)*(1-q**7))
               - q/prod(1-q**i for i in range(1, 8)))
    parameter_denominator = prod(1-q**p['e'] for p in parameters)
    resolution_numerator = (sum(value*q**degree for degree, value in beta0.items())
                            - sum(value*q**degree for degree, value in beta1.items()))
    assert cancel(hilbert*parameter_denominator-resolution_numerator) == 0
    return {'beta0': dict(sorted(beta0.items())), 'beta1': beta1,
            'numerator_coefficients': numerator, 'source_dimensions': dimensions,
            'character_checked_through_coefficient_degree': maximum,
            'all_degree_rational_identity_checked': True,
            'rational_formula': '(1+q^4+q^5+q^6)/((1-q)(1-q^2)(1-q^3)^2(1-q^4)(1-q^5)(1-q^7))-q/prod_{j=1}^7(1-q^j)',
            'full_shift_exhaustion_input': 'injective relation matrix; all-degree rational Hilbert identity; global H28 generation'}


def primitive_vector(values):
    denominator = lcm(*(value.denominator for value in values if value))
    vector = [int(value*denominator) for value in values]
    content = gcd(*vector)
    assert content
    if next(value for value in vector if value) < 0:
        content = -content
    return [value//content for value in vector]


def seven_parameter_hsop(result):
    """Certify a seven-form HSOP by one exact determinant residue.

    Killing the first six formal parameters and Y6-Y7 restricts det(C)
    to a scalar times Y7^35.  A nonzero scalar proves finiteness over
    these seven forms.  The completed resolution implies CM, so the
    finite graded module over the resulting P7 is free.
    """
    prime = result['field_prime']
    point = [0]*6+[1, 1]
    matrix = np.zeros((28, 28), dtype=np.int64)
    for column, relation in enumerate(result['relations']):
        for row, powers, coefficient in relation['terms']:
            value = int(coefficient) % prime
            for scalar, exponent in zip(point, powers):
                value = value*pow(scalar, exponent, prime) % prime
            matrix[row, column] = (matrix[row, column]+value) % prime
    determinant, independent = determinant_mod(matrix, prime)
    assert determinant
    determinant_degree = (sum(r['e'] for r in result['relations'])
                          - sum(r['e'] for r in result['representatives']))
    assert determinant_degree == 245
    shifts = {0: 1, 3: 1, 4: 2, 5: 2, 6: 4, 7: 5,
              8: 5, 9: 5, 10: 4, 11: 3, 12: 2, 13: 1}
    q = symbols('q')
    free_numerator = sum(count*q**degree for degree, count in shifts.items())
    old_numerator = (sum(int(count)*q**int(degree) for degree, count in result['hilbert']['beta0'].items())
                     - sum(int(count)*q**int(degree) for degree, count in result['hilbert']['beta1'].items()))
    assert cancel(free_numerator*(1-q**7)-old_numerator) == 0
    assert sum(shifts.values()) == 35
    # In the HSOP quotient only z=Y6=Y7 remains.  There are no
    # relations below coefficient degree13.  The three degree13
    # relations involve precisely z times the four degree6 representatives.
    # A nonsingular minor on representatives7,8,9 leaves z*h6 as a basis.
    additional = [{'parameter_index': 7, 'representative_index': i} for i in range(7)]
    actual_shifts = Counter(r['e'] for r in result['representatives'])
    actual_shifts.update(result['representatives'][i]['e']+7 for i in range(7))
    assert dict(actual_shifts) == shifts
    degree13 = [r for r in result['relations'] if r['e'] == 13]
    assert [r['id'] for r in degree13] == [0, 1, 2]
    assert [r['e'] for r in result['representatives'][6:10]] == [6]*4
    complement_matrix = np.zeros((3, 3), dtype=np.int64)
    for row, relation in enumerate(degree13):
        for index, powers, coefficient in relation['terms']:
            if not any(powers[:6]):
                assert index in (6, 7, 8, 9) and sum(powers[6:]) == 1
                if index != 6:
                    complement_matrix[row, index-7] += int(coefficient) % prime
    complement_matrix %= prime
    complement_det, complement_independent = determinant_mod(complement_matrix, prime)
    assert complement_det
    return {'parameter_names': result['parameter_variables'][:6]
                              + ['K_7_11-K_7_12'],
            'coefficient_degrees': [2, 3, 4, 5, 5, 6, 7],
            'formal_specialization_point': point, 'prime': prime,
            'determinant_mod_prime': determinant,
            'determinant_independently_recomputed': independent,
            'determinant_coefficient_degree': determinant_degree,
            'omitted_parameter_annihilator_power': 35,
            'free_module_rank': 35, 'free_module_shifts': shifts,
            'max_free_basis_weight': 78,
            'explicit_free_basis_constructed': True,
            'original_basis_representative_indices': list(range(28)),
            'additional_basis': additional,
            'degree13_complement_minor': {
                'representative_indices': [7, 8, 9],
                'relation_indices': [0, 1, 2], 'prime': prime,
                'determinant_mod_prime': complement_det,
                'independently_recomputed': complement_independent}}


def run(args):
    started = time.monotonic()
    assert 13 <= args.max_degree <= 20
    assert isprime(args.prime) and 2 < args.prime < 65536
    data, generator_hash = read_json(args.generators)
    certificate, certificate_hash = read_json(args.parameter_quotient)
    assert certificate['input_files']['generators'] == generator_hash
    assert data['generator_table_binding'] == certificate['input_binding']
    representatives, representative_values, parameters, parameter_values = reconstruct_inputs(data, certificate)
    inventory = hilbert_inventory(representatives, parameters)
    degrees = tuple(parameter['e'] for parameter in parameters)

    @lru_cache(None)
    def monomials(weight, position=0):
        if weight < 0:
            return ()
        if position == 8:
            return ((),) if weight == 0 else ()
        return tuple((power,)+tail for power in range(weight//degrees[position]+1)
                     for tail in monomials(weight-power*degrees[position], position+1))

    @lru_cache(None)
    def parameter_value(word):
        if not any(word):
            return SOURCE_CONTEXT.constant(1)
        i = next(i for i, exponent in enumerate(word) if exponent)
        lower = tuple(exponent-int(i == j) for j, exponent in enumerate(word))
        return parameter_values[i]*parameter_value(lower)

    @lru_cache(None)
    def parameter_multiplier(word):
        result = Fraction(1)
        for parameter, exponent in zip(parameters, word):
            result *= Fraction(parameter['primitive_multiplier'])**exponent
        return result

    result = {'schema': 'e14-pure-octic-P8-module-presentation-v1',
              'input_files': {'generators': generator_hash, 'parameter_quotient': certificate_hash},
              'input_binding': certificate['input_binding'], 'field_prime': args.prime,
              'coefficient_ring': 'QQ', 'parameter_variables': [p['name'] for p in parameters],
              'parameters': parameters, 'representatives': representatives,
              'hilbert': inventory, 'max_degree': args.max_degree,
              'relation_term_format': '[representative_index, parameter_exponents, integer_coefficient]',
              'relation_coordinates': 'original parameters and original representative words',
              'source_full_D_invariance_and_bidegrees_checked': True,
              'source_identity_method': 'exact QQ on faithful homogeneous D-invariant chart b8=1,b7=0; b4 free',
              'full_source_expansion_per_relation': False,
              'relations': [], 'rows': [], 'complete': False}

    for degree in range(13, args.max_degree+1):
        block_started = time.monotonic()
        labels = [(i, word) for i, representative in enumerate(representatives)
                  for word in monomials(degree-representative['e'])]
        lookup = {label: i for i, label in enumerate(labels)}
        values = [representative_values[i]*parameter_value(word) for i, word in labels]
        scales = [Fraction(representatives[i]['primitive_multiplier'])*parameter_multiplier(word)
                  for i, word in labels]
        dictionaries = [value.to_dict() for value in values]
        source_monomials = sorted(set().union(*(set(value) for value in dictionaries)))
        columns, rows = len(labels), len(source_monomials)
        print({'phase': 'exact_kernel_start', 'degree': degree, 'weight': 6*degree,
               'coefficient_rows': rows, 'module_columns': columns,
               'expected_source_rank': inventory['source_dimensions'][degree]}, flush=True)
        matrix = fmpz_mat(rows, columns, [d.get(m, 0) for m in source_monomials for d in dictionaries])
        nullspace, nullity = matrix.nullspace()
        assert columns-nullity == inventory['source_dimensions'][degree]
        assert nullspace.nrows() == nullspace.ncols() == columns
        selection = DenseImageEchelon(columns, args.prime)
        selected_vectors, selected_descriptors = [], []
        lower_count = 0
        for relation in result['relations']:
            for shift in monomials(degree-relation['e']):
                vector = [0]*columns
                for index, word, coefficient in relation['terms']:
                    target = tuple(a+b for a, b in zip(word, shift))
                    vector[lookup[index, target]] += int(coefficient)
                residue = np.asarray([value % args.prime for value in vector], dtype=np.int64)
                chosen = selection.insert_batch([residue])
                lower_count += 1
                if chosen:
                    selected_vectors.append(residue)
                    selected_descriptors.append({'relation_id': relation['id'], 'parameter_exponents': list(shift)})
        old_rank = selection.rank
        expected_new = inventory['beta1'].get(degree, 0)
        assert old_rank == lower_count
        assert old_rank+expected_new == nullity
        new_relations = []
        for j in range(nullity):
            vector = primitive_vector([Fraction(int(nullspace[i, j]))*scales[i] for i in range(columns)])
            residue = np.asarray([value % args.prime for value in vector], dtype=np.int64)
            if not selection.insert_batch([residue]):
                continue
            terms = [[i, list(word), str(coefficient)]
                     for (i, word), coefficient in zip(labels, vector) if coefficient]
            residual = RATIONAL_CONTEXT.constant(0)
            for value, coefficient, scale in zip(values, vector, scales):
                if coefficient:
                    q = Fraction(coefficient)/scale
                    residual += fmpq(q.numerator, q.denominator)*RATIONAL_CONTEXT.from_dict(value.to_dict())
            assert not residual
            relation = {'id': len(result['relations']), 'e': degree, 'weight': 6*degree,
                        'terms': terms, 'primitive_integer_coefficients': True,
                        'source_QQ_identity_verified_on_faithful_chart': True,
                        'max_coefficient_digits': max(len(str(abs(int(term[2])))) for term in terms)}
            result['relations'].append(relation)
            new_relations.append(relation['id'])
            selected_vectors.append(residue)
            selected_descriptors.append({'relation_id': relation['id'], 'parameter_exponents': [0]*8})
            if selection.rank == nullity:
                break
        assert selection.rank == nullity and len(new_relations) == expected_new
        minor = selection.certify_minor(selected_vectors)
        pivots = minor.pop('minor_rows')
        minor['minor_module_columns'] = [[labels[i][0], list(labels[i][1])] for i in pivots]
        output = {'degree': degree, 'weight': 6*degree, 'module_columns': columns,
                  'coefficient_rows': rows, 'source_rank_QQ': columns-nullity,
                  'kernel_dimension_QQ': nullity, 'lower_relation_products': lower_count,
                  'lower_relation_rank_mod_prime': old_rank, 'new_relation_ids': new_relations,
                  'selected_relation_products': selected_descriptors, **minor,
                  'seconds': time.monotonic()-block_started}
        result['rows'].append(output)
        result['seconds'] = time.monotonic()-started
        write_certificate(args.output, result)
        print({key: output[key] for key in ('degree', 'source_rank_QQ', 'kernel_dimension_QQ',
               'lower_relation_rank_mod_prime', 'new_relation_ids', 'seconds')}, flush=True)

    if args.max_degree == 20:
        assert len(result['relations']) == 28
        rng = random.Random(829311)
        for attempt in range(10):
            point = [rng.randrange(1, 20) for _ in range(8)]
            matrix = np.zeros((28, 28), dtype=np.int64)
            for j, relation in enumerate(result['relations']):
                for i, word, coefficient in relation['terms']:
                    value = int(coefficient) % args.prime
                    for scalar, exponent in zip(point, word):
                        value = value*pow(scalar, exponent, args.prime) % args.prime
                    matrix[i, j] = (matrix[i, j]+value) % args.prime
            determinant, independent = determinant_mod(matrix, args.prime)
            if determinant:
                break
        assert determinant
        result['formal_parameter_matrix_specialization'] = {
            'point': point, 'prime': args.prime, 'determinant_mod_prime': determinant,
            'independently_recomputed': independent}
        result['complete'] = True
        result['full_P8_presentation_proved'] = True
        result['max_relation_weight'] = 120
        result['seven_parameter_hsop'] = seven_parameter_hsop(result)
        result['mathematical_dependencies'] = [
            'the displayed H28 generate A_g over P8, from the complete P23 certificate',
            'the nonzero formal parameter determinant makes the relation map injective',
            'the three-pole constant-term formula gives the full Hilbert series',
            'a graded surjection with identical Hilbert series is an isomorphism',
            'homogeneous D-invariant source polynomials are detected by b8=1,b7=0',
        ]
    result['seconds'] = time.monotonic()-started
    write_certificate(args.output, result)
    print({'complete': result['complete'], 'relations': len(result['relations']),
           'seconds': result['seconds']}, flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--generators', required=True)
    parser.add_argument('--parameter-quotient', required=True)
    parser.add_argument('--output', required=True)
    parser.add_argument('--max-degree', type=int, default=20)
    parser.add_argument('--prime', type=int, default=32003)
    run(parser.parse_args())
