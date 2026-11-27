#!/usr/bin/env python3
"""Independently certify the complete P8-module presentation of A_g.

The producer is not imported.  The eight parameters are reconstructed by
an exact RREF of the original nine-variable derivation, and the 28 module
words are recovered from the current input certificates.  All 28 relations
are expanded in ZZ[b0,...,b8] after denominators are cleared.  A nonzero
specialization of the *formal* parameter matrix proves its injectivity.

Completeness uses the previously proved global P23-generation theorem,
restricted to quintic coefficient degree zero.  The full Hilbert identity
is checked by polynomial cross multiplication, not by extrapolation from
a finite series.  The rational expression follows from the three inner
residues z=q and z=+/-sqrt(q) of the pure-octic character integral.
"""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
import gzip
import hashlib
import json
from math import gcd, lcm, prod
from pathlib import Path
from time import monotonic

from flint import fmpq_mat, fmpz_mat, fmpz_mpoly_ctx


PARAMETER_DEGREES = (2, 3, 4, 5, 5, 6, 7, 7)
PARAMETER_SELECTION = ((2, 0), (3, 1), (4, 3), (5, 1),
                       (5, 4), (6, 9), (7, 11), (7, 12))


def read_json(path):
    raw = path.read_bytes()
    payload = gzip.decompress(raw) if path.suffix == '.gz' else raw
    return json.loads(payload), hashlib.sha256(payload).hexdigest()


@lru_cache(None)
def monomials(variables, degree, index_sum):
    """Same specified monomial order, with an independent RREF backend."""
    if variables == 0:
        return ((),) if degree == index_sum == 0 else ()
    index = 9-variables
    if degree < 0 or index_sum < index*degree or index_sum > 8*degree:
        return ()
    return tuple((exponent,)+tail
                 for exponent in range(degree+1)
                 for tail in monomials(variables-1, degree-exponent,
                                       index_sum-index*exponent))


def octic_kernel(degree):
    source = monomials(9, degree, 6*degree)
    target = monomials(9, degree, 6*degree+1)
    lookup = {monomial: i for i, monomial in enumerate(target)}
    entries = [0]*(len(source)*len(target))
    for column, monomial in enumerate(source):
        for i in range(8):
            if monomial[i]:
                shifted = list(monomial)
                shifted[i] -= 1
                shifted[i+1] += 1
                entries[lookup[tuple(shifted)]*len(source)+column] += (i+1)*monomial[i]
    reduced, rank = fmpq_mat(len(target), len(source), entries).rref()
    pivots = [next(j for j in range(len(source)) if reduced[i, j]) for i in range(rank)]
    assert len(set(pivots)) == rank
    result = []
    for free_column in range(len(source)):
        if free_column in pivots:
            continue
        coefficients = {source[free_column]: Fraction(1)}
        for i, pivot in enumerate(pivots):
            value = reduced[i, free_column]
            if value:
                coefficients[source[pivot]] = -Fraction(int(value.p), int(value.q))
        result.append(coefficients)
    return result


def verify_source_derivative(terms, degree):
    derivative = defaultdict(int)
    for monomial, coefficient in terms.items():
        assert len(monomial) == 9 and all(type(x) is int and x >= 0 for x in monomial)
        assert sum(monomial) == degree
        assert sum((j-6)*m for j, m in enumerate(monomial)) == 0
        for j in range(8):
            if monomial[j]:
                target = list(monomial)
                target[j] -= 1
                target[j+1] += 1
                derivative[tuple(target)] += coefficient*(j+1)*monomial[j]
    assert not any(derivative.values())


def primitive_integer_polynomial(ctx, coefficients):
    denominator = lcm(*(c.denominator for c in coefficients.values()))
    return ctx.from_dict({m: c.numerator*(denominator//c.denominator)
                          for m, c in coefficients.items()}), denominator


def poly_add(left, right, sign=1):
    result = list(left)+[0]*max(0, len(right)-len(left))
    for i, value in enumerate(right):
        result[i] += sign*value
    while len(result) > 1 and result[-1] == 0:
        result.pop()
    return result


def poly_multiply(left, right):
    result = [0]*(len(left)+len(right)-1)
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            result[i+j] += a*b
    while len(result) > 1 and result[-1] == 0:
        result.pop()
    return result


def denominator_polynomial(degrees):
    result = [1]
    for degree in degrees:
        result = poly_multiply(result, [1]+[0]*(degree-1)+[-1])
    return result


def count_polynomial(counts):
    return [counts.get(i, 0) for i in range(max(counts)+1)]


def verify_full_hilbert_identity(beta0, beta1):
    numerator = poly_add(count_polynomial(beta0), count_polynomial(beta1), -1)
    # H(q)=(1+q^4+q^5+q^6)/D1-q/D2, from the exact residue calculation.
    d1 = denominator_polynomial((1, 2, 3, 3, 4, 5, 7))
    d2 = denominator_polynomial(tuple(range(1, 8)))
    d8 = denominator_polynomial(PARAMETER_DEGREES)
    left = poly_multiply(numerator, poly_multiply(d1, d2))
    right = poly_multiply(d8, poly_add(poly_multiply([1, 0, 0, 0, 1, 1, 1], d2),
                                      poly_multiply([0, 1], d1), -1))
    assert left == right, 'The full rational Hilbert identity failed.'

    # Independent coefficient check of the character formula, as a coding check.
    maximum = 50
    character = [[0]*(2*maximum+1) for _ in range(maximum+1)]
    character[0][0] = 1
    for index in range(9):
        for degree in range(1, maximum+1):
            for index_sum in range(index, 2*maximum+1):
                character[degree][index_sum] += character[degree-1][index_sum-index]
    source_dimensions = [row[2*e]-(row[2*e-1] if e else 0)
                         for e, row in enumerate(character)]
    free_dimensions = [1]+[0]*maximum
    for degree in PARAMETER_DEGREES:
        for e in range(degree, maximum+1):
            free_dimensions[e] += free_dimensions[e-degree]
    predicted = [sum(numerator[j]*free_dimensions[e-j]
                     for j in range(min(e+1, len(numerator))))
                 for e in range(maximum+1)]
    assert predicted == source_dimensions
    return numerator, source_dimensions


def determinant_mod(matrix, prime):
    data = [[value % prime for value in row] for row in matrix]
    answer = 1
    for column in range(len(data)):
        pivot = next((row for row in range(column, len(data)) if data[row][column]), None)
        assert pivot is not None, 'The formal parameter specialization is singular.'
        if pivot != column:
            data[pivot], data[column] = data[column], data[pivot]
            answer = -answer
        value = data[column][column]
        answer = answer*value % prime
        inverse = pow(value, -1, prime)
        for row in range(column+1, len(data)):
            scale = data[row][column]*inverse % prime
            for j in range(column+1, len(data)):
                data[row][j] = (data[row][j]-scale*data[column][j]) % prime
    return answer % prime


def relation_matrix_specialization(relations, point, prime):
    matrix = [[0]*28 for _ in range(28)]
    for column, relation in enumerate(relations):
        for row, exponents, text in relation['terms']:
            matrix[row][column] += int(text)*prod(pow(int(x), exponent, prime)
                                                 for x, exponent in zip(point, exponents))
            matrix[row][column] %= prime
    return matrix


def verify(args):
    started = monotonic()
    source, source_hash = read_json(args.generators)
    quotient, quotient_hash = read_json(args.parameter_quotient)
    certificate, certificate_hash = read_json(args.certificate)
    assert certificate['schema'] == 'e14-pure-octic-P8-module-presentation-v1'
    assert certificate['input_files'] == {'generators': source_hash,
                                          'parameter_quotient': quotient_hash}
    assert certificate['coefficient_ring'] == 'QQ'
    assert quotient['global_P23_spanning_proved'] is True
    assert quotient['global_P23_minimality_proved'] is True
    assert quotient['minimal_P23_generator_count_QQ_if_proved'] == 214

    cctx = fmpz_mpoly_ctx.get(tuple('b'+str(i) for i in range(8))+('c',), 'lex')
    ctx = fmpz_mpoly_ctx.get(tuple('b'+str(i) for i in range(9)), 'lex')
    source_values, source_gradings, canonical = {}, {}, []
    for generator in source['generators']:
        name, weight = generator['name'], generator['weight']
        assert name not in source_gradings
        terms, derivative, quintic_degrees = defaultdict(int), defaultdict(int), set()
        for coefficient, exponents in generator['terms']:
            assert type(coefficient) is int and coefficient
            assert len(exponents) == 15 and all(type(e) is int and e >= 0 for e in exponents)
            assert 4*sum(exponents[:6])+6*sum(exponents[6:14])+3*exponents[14] == weight
            assert sum((i-4)*e for i, e in enumerate(exponents[:6]))+sum((j-6)*e for j, e in enumerate(exponents[6:14]))+exponents[14] == 0
            quintic_degrees.add(sum(exponents[:6]))
            terms[tuple(exponents)] += coefficient
            for index in range(14):
                if index == 5 or not exponents[index]:
                    continue
                target = list(exponents)
                target[index] -= 1
                if index == 13:
                    target[14] += 2
                    scalar = 8
                else:
                    target[index+1] += 1
                    scalar = index+1 if index < 6 else index-5
                derivative[tuple(target)] += coefficient*exponents[index]*scalar
        assert len(quintic_degrees) == 1 and not any(derivative.values())
        quintic_degree = quintic_degrees.pop()
        terms = {m: c for m, c in terms.items() if c}
        canonical.append({'name': name, 'weight': weight,
                          'terms': [[list(m), [c, 1]] for m, c in sorted(terms.items())]})
        source_gradings[name] = (weight, quintic_degree)
        if quintic_degree == 0:
            source_values[name] = cctx.from_dict({m[6:]: c for m, c in terms.items()})
    canonical.sort(key=lambda item: (item['name'], item['weight']))
    digest = hashlib.sha256(json.dumps(canonical, sort_keys=True, separators=(',', ':'),
                                       ensure_ascii=True).encode('ascii')).hexdigest()
    binding = {'schema': 'e14-exact-named-generators-v1', 'count': len(canonical), 'sha256': digest}
    assert len(canonical) == 232 and binding == certificate['input_binding'] == quotient['input_binding']

    expected_words = [row['R_word'] for row in quotient['low_QQ_module_representatives'] if row['d'] == 0]
    for row in quotient['rows']:
        if row['d'] == 0 and row['k'] > 58:
            expected_words.extend([[name for index in word for name in quotient['candidate_words'][index]]
                                   for word in row['quotient_spanning_words']])
    assert len(expected_words) == 28
    assert expected_words == [row['R_word'] for row in certificate['representatives']]
    representatives, representative_degrees = [], []
    for row in certificate['representatives']:
        value, weight = cctx.constant(1), 0
        for name in row['R_word']:
            assert source_gradings[name][1] == 0
            value *= source_values[name]
            weight += source_gradings[name][0]
        assert weight == row['weight'] == 6*row['e']
        assert all(m[-1] % 2 == 0 for m in value.to_dict())
        b_terms = {tuple(int(x) for x in m[:-1])+(int(m[-1])//2,): int(c)
                   for m, c in value.to_dict().items()}
        verify_source_derivative(b_terms, row['e'])
        representatives.append(ctx.from_dict(b_terms))
        representative_degrees.append(row['e'])

    parameter_values, parameter_denominators = [], []
    kernels = {degree: octic_kernel(degree) for degree in range(2, 8)}
    assert [len(kernels[degree]) for degree in range(2, 8)] == [1, 2, 4, 6, 11, 16]
    expected_names = ['K_'+str(degree)+'_'+str(index) for degree, index in PARAMETER_SELECTION]
    assert certificate['parameter_variables'] == expected_names
    assert [row['name'] for row in certificate['parameters']] == expected_names
    assert len(certificate['parameters']) == 8
    for position, ((degree, index), row) in enumerate(zip(PARAMETER_SELECTION, certificate['parameters'])):
        assert row['P23_index'] == position+4 and row['e'] == degree and row['weight'] == 6*degree
        coefficients = kernels[degree][index]
        serialized = {tuple(monomial): Fraction(coefficient) for coefficient, monomial in row['source_terms']}
        assert len(serialized) == len(row['source_terms']) and serialized == coefficients
        verify_source_derivative(coefficients, degree)
        value, denominator = primitive_integer_polynomial(ctx, coefficients)
        parameter_values.append(value)
        parameter_denominators.append(denominator)

    @lru_cache(None)
    def parameter_power(index, exponent):
        return parameter_values[index]**exponent

    def parameter_product(exponents):
        value = ctx.constant(1)
        for index, exponent in enumerate(exponents):
            if exponent:
                value *= parameter_power(index, exponent)
        return value

    rows = certificate['relations']
    assert len(rows) == 28 and [row['id'] for row in rows] == list(range(28))
    relation_degrees, total_terms, maximum_source_terms = [], 0, 0
    for relation in rows:
        degree = relation['e']
        assert relation['weight'] == 6*degree
        relation_degrees.append(degree)
        denominator = 1
        seen = set()
        coefficient_gcd = 0
        for representative, exponents, text in relation['terms']:
            assert type(representative) is int and 0 <= representative < 28
            assert len(exponents) == 8 and all(type(e) is int and e >= 0 for e in exponents)
            assert representative_degrees[representative]+sum(e*w for e, w in zip(exponents, PARAMETER_DEGREES)) == degree
            assert any(exponents), 'A constant matrix entry would violate minimality.'
            key = representative, tuple(exponents)
            assert key not in seen
            seen.add(key)
            coefficient = int(text)
            assert str(coefficient) == text and coefficient
            coefficient_gcd = gcd(coefficient_gcd, coefficient)
            denominator = lcm(denominator, prod(d**e for d, e in zip(parameter_denominators, exponents)))
        assert coefficient_gcd == 1
        actual = ctx.constant(0)
        for representative, exponents, text in relation['terms']:
            term_denominator = prod(d**e for d, e in zip(parameter_denominators, exponents))
            summand = parameter_product(exponents)*representatives[representative]
            maximum_source_terms = max(maximum_source_terms, len(summand))
            actual += (int(text)*(denominator//term_denominator))*summand
        assert not actual, {'relation': relation['id'], 'nonzero_source_terms': len(actual)}
        total_terms += len(relation['terms'])
        if args.verbose:
            print(json.dumps({'relation': relation['id'], 'weight': 6*degree,
                              'integer_source_identity': 'PASS'}), flush=True)

    specialization = certificate['formal_parameter_matrix_specialization']
    point, prime = specialization['point'], specialization['prime']
    assert len(point) == 8 and prime == 32003
    determinant = determinant_mod(relation_matrix_specialization(rows, point, prime), prime)
    assert determinant and determinant == specialization['determinant_mod_prime']
    beta0, beta1 = Counter(representative_degrees), Counter(relation_degrees)
    numerator, dimensions = verify_full_hilbert_identity(beta0, beta1)
    assert sum(beta0.values()) == sum(beta1.values()) == 28

    # The full determinant is weighted homogeneous.  On the last-parameter
    # diagonal all surviving terms therefore have ordinary degree 245/7.
    hsop_point = [0, 0, 0, 0, 0, 0, 1, 1]
    hsop_determinant = determinant_mod(relation_matrix_specialization(rows, hsop_point, prime), prime)
    determinant_degree = sum(relation_degrees)-sum(representative_degrees)
    assert determinant_degree == 245 and determinant_degree % 7 == 0
    assert hsop_determinant == 9089
    seven_shifts = {0: 1, 3: 1, 4: 2, 5: 2, 6: 4, 7: 5, 8: 5,
                    9: 5, 10: 4, 11: 3, 12: 2, 13: 1}
    seven_numerator = count_polynomial(seven_shifts)
    assert poly_multiply(seven_numerator, denominator_polynomial((7,))) == numerator
    assert sum(seven_shifts.values()) == 35
    additional_representatives = list(range(7))
    free_basis_degrees = representative_degrees+[7+representative_degrees[i]
                                                for i in additional_representatives]
    assert Counter(free_basis_degrees) == Counter(seven_shifts)
    assert min(relation_degrees) == 13
    assert [i for i, e in enumerate(representative_degrees) if e <= 5] == list(range(6))
    assert [i for i, e in enumerate(representative_degrees) if e == 6] == [6, 7, 8, 9]
    assert [i for i, e in enumerate(relation_degrees) if e == 13] == [0, 1, 2]
    # In the P7_+ quotient only Z=Y7=Y6 survives.  At degree13 the
    # presentation is three relations among Z*H6,...,Z*H9.  No higher
    # relation, nor a positive-parameter multiple of a lower one, occurs.
    quotient_minor = [[0]*3 for _ in range(3)]
    for relation_index in range(3):
        for representative, exponents, text in rows[relation_index]['terms']:
            if any(exponents[:6]):
                continue
            assert representative in (6, 7, 8, 9) and sum(exponents[6:]) == 1
            if representative in (7, 8, 9):
                quotient_minor[relation_index][representative-7] += int(text)
    complement_determinant = determinant_mod(quotient_minor, prime)
    complement_determinant_ZZ = int(fmpz_mat(quotient_minor).det())
    assert complement_determinant == complement_determinant_ZZ % prime == 17807
    assert complement_determinant_ZZ != 0
    hsop_certificate = {
        'parameter_names': expected_names[:6]+[expected_names[6]+'-'+expected_names[7]],
        'coefficient_degrees': [2, 3, 4, 5, 5, 6, 7],
        'formal_specialization_point': hsop_point,
        'prime': prime, 'determinant_mod_prime': hsop_determinant,
        'determinant_coefficient_degree': determinant_degree,
        'omitted_parameter_annihilator_power': determinant_degree//7,
        'free_module_rank': sum(seven_shifts.values()),
        'free_module_shifts': {str(k): v for k, v in seven_shifts.items()},
        'max_free_basis_weight': 6*max(seven_shifts),
        'explicit_free_basis_constructed': True,
        'original_basis_representative_indices': list(range(28)),
        'additional_basis': [{'parameter_index': 7, 'representative_index': i}
                             for i in additional_representatives],
        'degree13_complement_minor': {
            'representative_indices': [7, 8, 9], 'relation_indices': [0, 1, 2],
            'prime': prime, 'determinant_mod_prime': complement_determinant,
        },
    }
    for key, value in hsop_certificate.items():
        actual = certificate['seven_parameter_hsop'][key]
        if isinstance(value, dict):
            assert all(actual[k] == v for k, v in value.items()), key
        else:
            assert actual == value, key
    result = {
        'schema': 'e14-pure-octic-P8-module-independent-check-v2',
        'status': 'PASS', 'relations': 28, 'relation_terms': total_terms,
        'source_ring': 'ZZ[b0,...,b8]', 'source_variables': 9,
        'all_original_source_integer_identities_expanded': True,
        'maximum_expanded_summand_terms': maximum_source_terms,
        'independent_parameter_D_kernel_RREF': True,
        'source_generator_D_derivatives_and_gradings': True,
        'producer_imported': False, 'producer_ranks_or_chart_used': False,
        'matrix_entries_have_positive_degree': True,
        'formal_parameter_matrix_determinant_mod_prime': determinant,
        'formal_parameter_matrix_prime': prime,
        'formal_parameter_matrix_point': point,
        'full_rational_Hilbert_identity_cross_multiplied': True,
        'character_series_checked_through_coefficient_degree': len(dimensions)-1,
        'beta0': dict(sorted(beta0.items())), 'beta1': dict(sorted(beta1.items())),
        'numerator': numerator,
        'presentation_complete_given_previous_global_P23_generation': True,
        'max_relation_weight': 6*max(relation_degrees),
        'seven_parameter_hsop_independently_recomputed': hsop_certificate,
        'seven_parameter_Hilbert_numerator_identity_verified': True,
        'seven_parameter_explicit_free_basis_words_verified': True,
        'degree13_complement_minor_exact_determinant': str(complement_determinant_ZZ),
        'certificate_decompressed_sha256': certificate_hash,
        'input_files': {'generators': source_hash, 'parameter_quotient': quotient_hash},
        'seconds': round(monotonic()-started, 3),
    }
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(result, ensure_ascii=False, indent=2)+'\n')
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--generators', type=Path, required=True)
    parser.add_argument('--parameter-quotient', type=Path, required=True)
    parser.add_argument('--certificate', type=Path, required=True)
    parser.add_argument('--output', type=Path)
    parser.add_argument('--verbose', action='store_true')
    print(json.dumps(verify(parser.parse_args())), flush=True)
