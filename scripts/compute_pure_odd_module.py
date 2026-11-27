#!/usr/bin/env python3
"""Construct the pure-octic odd module over the eight fixed parameters.

The 28 pure-octic even P8-generators times the 15 odd A_g-generators
give a known global P8 generating set.  Exact source ranks compress it.
The first-relation bound 165 is inherited from the d=0 strand of the
existing multigraded P23 free resolution of M, not from Cohen--Macaulayness.
"""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from math import gcd, lcm
from pathlib import Path
from time import monotonic

from flint import fmpq_mat, fmpz_mat, fmpz_mpoly_ctx, nmod_mat

from compute_even_parameter_quotient import read_json
from compute_even_fiber_generation import write_certificate
from compute_pure_octic_relations import reconstruct_inputs, primitive_chart
from verify_odd_quotient_dimensions import odd_bigraded_dimension


def pivots(matrix):
    reduced, rank = matrix.rref()
    answer, column = [], 0
    for row in range(rank):
        while not reduced[row, column]:
            column += 1
        answer.append(column)
        column += 1
    return answer


def primitive_vector(values):
    denominator = lcm(*(value.denominator for value in values if value))
    result = [int(value*denominator) for value in values]
    common = gcd(*result)
    if next(value for value in result if value) < 0:
        common = -common
    return [value//common for value in result]


def run(args):
    started = monotonic()
    source, source_hash = read_json(args.generators)
    quotient, quotient_hash = read_json(args.parameter_quotient)
    assert source_hash == quotient['input_files']['generators']
    even_representatives, even_values, parameters, parameter_values = reconstruct_inputs(source, quotient)
    chart_ctx = fmpz_mpoly_ctx.get(tuple('b'+str(i) for i in range(7)))
    parameter_degrees = tuple(parameter['e'] for parameter in parameters)
    odd = []
    for generator in source['generators']:
        if generator['weight'] % 2 == 0 or any(any(m[:6]) for _, m in generator['terms']):
            continue
        coefficients, derivative = defaultdict(int), defaultdict(int)
        degree = (generator['weight']-3)//6
        for coefficient, monomial in generator['terms']:
            assert monomial[-1] % 2 == 1
            powers = tuple(monomial[6:14])+((monomial[-1]-1)//2,)
            assert sum(powers) == degree
            assert sum((i-6)*n for i, n in enumerate(powers)) == -1
            coefficients[powers] += coefficient
            for index in range(8):
                if powers[index]:
                    target = list(powers)
                    target[index] -= 1
                    target[index+1] += 1
                    derivative[tuple(target)] += (index+1)*powers[index]*coefficient
        assert not any(derivative.values())
        value, multiplier = primitive_chart(dict(coefficients))
        odd.append({'R_name': generator['name'], 'e': degree, 'weight': generator['weight'],
                    'chart': value, 'primitive_multiplier': multiplier})
    assert len(odd) == 15
    candidates = defaultdict(list)
    seen = set()
    for i, even in enumerate(even_representatives):
        for odd_generator in odd:
            word = tuple(sorted(even['R_word']+[odd_generator['R_name']]))
            if word in seen:
                continue
            seen.add(word)
            degree = even['e']+odd_generator['e']
            candidates[degree].append({'R_word': list(word), 'e': degree, 'weight': 6*degree+3,
                                      'primitive_multiplier': str(Fraction(even['primitive_multiplier'])
                                                                  *odd_generator['primitive_multiplier']),
                                      'chart': even_values[i]*odd_generator['chart']})
    assert max(candidates) <= 19
    for records in candidates.values():
        records.sort(key=lambda record: record['R_word'])

    @lru_cache(None)
    def parameter_monomials(degree, position=0):
        if degree < 0:
            return ()
        if position == 8:
            return ((),) if degree == 0 else ()
        return tuple((power,)+tail for power in range(degree//parameter_degrees[position]+1)
                     for tail in parameter_monomials(degree-power*parameter_degrees[position], position+1))

    @lru_cache(None)
    def parameter_product(word):
        if not any(word):
            return chart_ctx.constant(1)
        index = next(i for i, power in enumerate(word) if power)
        lower = tuple(power-int(i == index) for i, power in enumerate(word))
        return parameter_values[index]*parameter_product(lower)

    @lru_cache(None)
    def parameter_scale(word):
        value = Fraction(1)
        for parameter, power in zip(parameters, word):
            value *= Fraction(parameter['primitive_multiplier'])**power
        return value

    representatives, representative_values = [], []
    result = {'schema': 'e14-pure-octic-odd-P8-module-v1', 'coefficient_ring': 'QQ',
              'input_files': {'generators': source_hash, 'parameter_quotient': quotient_hash},
              'input_binding': quotient['input_binding'], 'parameters': parameters,
              'odd_generators': [{k: value for k, value in item.items()
                                  if k not in ('chart', 'primitive_multiplier')} for item in odd],
              'representatives': representatives, 'generator_checks': [], 'relations': [],
              'relation_checks': [], 'complete': False, 'max_relation_weight': 165,
              'relation_bound_input': 'd=0 strand of the multigraded P23 M-resolution; t1<=165',
              'prime_for_selection': args.prime, 'generator_minimality_QQ': True}

    def save():
        write_certificate(args.output, result)

    for degree in range(20):
        block_started = monotonic()
        old_labels = [(i, word) for i, representative in enumerate(representatives)
                      for word in parameter_monomials(degree-representative['e'])]
        values = [representative_values[i]*parameter_product(word) for i, word in old_labels]
        new_candidates = candidates[degree]
        values += [record['chart'] for record in new_candidates]
        dictionaries = [value.to_dict() for value in values]
        coordinates = sorted(set().union(*(value.keys() for value in dictionaries)))
        dimension = odd_bigraded_dimension(0, degree)
        matrix = nmod_mat([[int(value.get(mon, 0)) % args.prime for value in dictionaries]
                           for mon in coordinates], args.prime) if coordinates else None
        selected = pivots(matrix) if matrix is not None else []
        assert len(selected) == dimension, (degree, len(selected), dimension)
        lower_count = len(old_labels)
        new_selected = [index-lower_count for index in selected if index >= lower_count]
        old_rank = len(selected)-len(new_selected)
        exact_lower = fmpz_mat(len(coordinates), lower_count)
        for column, value in enumerate(dictionaries[:lower_count]):
            lookup = {mon: i for i, mon in enumerate(coordinates)}
            for mon, coefficient in value.items():
                exact_lower[lookup[mon], column] = coefficient
        assert exact_lower.rank() == old_rank, degree
        for index in new_selected:
            record = new_candidates[index]
            representatives.append({key: value for key, value in record.items() if key != 'chart'})
            representative_values.append(record['chart'])
        check = {'e': degree, 'weight': 6*degree+3, 'dimension_M': dimension,
                 'parameter_columns': lower_count, 'global_candidate_columns': len(new_candidates),
                 'old_rank_QQ': old_rank, 'added_generators': len(new_selected),
                 'seconds': round(monotonic()-block_started, 3)}
        result['generator_checks'].append(check)
        print(check, flush=True)
        save()
    result['global_P8_generation_verified'] = True
    result['minimal_P8_generators'] = len(representatives)
    result['maximum_generator_weight'] = max(item['weight'] for item in representatives)
    save()
    if args.generators_only:
        result['seconds'] = round(monotonic()-started, 3)
        save()
        return

    full_ctx = fmpz_mpoly_ctx.get(tuple('b'+str(i) for i in range(8))+('c',), 'lex')
    original = {generator['name']: full_ctx.from_dict({tuple(m[6:]): c for c, m in generator['terms']})
                for generator in source['generators'] if all(not any(m[:6]) for _, m in generator['terms'])}
    full_representatives = []
    for record in representatives:
        value = full_ctx.constant(1)
        for name in record['R_word']:
            value *= original[name]
        full_representatives.append(value)
    full_parameters = []
    parameter_denominators = []
    for parameter in parameters:
        terms = {tuple(mon[:-1])+(2*mon[-1],): Fraction(coefficient)
                 for coefficient, mon in parameter['source_terms']}
        denominator = lcm(*(c.denominator for c in terms.values()))
        full_parameters.append(full_ctx.from_dict({m: int(c*denominator) for m, c in terms.items()}))
        parameter_denominators.append(denominator)

    @lru_cache(maxsize=1024)
    def full_parameter_word(word):
        result_value = full_ctx.constant(1)
        for value, power in zip(full_parameters, word):
            if power:
                result_value *= value**power
        return result_value

    for degree in range((args.max_weight-3)//6+1):
        block_started = monotonic()
        labels = [(i, word) for i, representative in enumerate(representatives)
                  for word in parameter_monomials(degree-representative['e'])]
        lookup = {label: i for i, label in enumerate(labels)}
        dictionaries = [(representative_values[i]*parameter_product(word)).to_dict()
                        for i, word in labels]
        coordinates = sorted(set().union(*(value.keys() for value in dictionaries)))
        matrix = nmod_mat([[int(value.get(mon, 0)) % args.prime for value in dictionaries]
                           for mon in coordinates], args.prime) if coordinates else None
        selected = pivots(matrix) if matrix is not None else []
        dimension = odd_bigraded_dimension(0, degree)
        assert len(selected) == dimension, (degree, len(selected), dimension)
        selected_set = set(selected)
        dependent = [i for i in range(len(labels)) if i not in selected_set]
        projection = {index: j for j, index in enumerate(dependent)}
        column_scales = [Fraction(representatives[i]['primitive_multiplier'])*parameter_scale(word)
                         for i, word in labels]
        old_rows = []
        for relation in result['relations']:
            for multiplier in parameter_monomials(degree-relation['e']):
                row = [0]*len(dependent)
                for representative, powers, coefficient in relation['terms']:
                    word = tuple(a+b for a, b in zip(powers, multiplier))
                    column = lookup[representative, word]
                    if column in projection:
                        value = Fraction(int(coefficient))/column_scales[column]
                        row[projection[column]] += (value.numerator
                                                    *pow(value.denominator, -1, args.prime)) % args.prime
                if any(row):
                    old_rows.append(row)
        old_matrix = nmod_mat([[value % args.prime for value in row] for row in old_rows], args.prime) if old_rows else None
        old_pivots = pivots(old_matrix) if old_matrix is not None else []
        new_targets = [dependent[j] for j in range(len(dependent)) if j not in set(old_pivots)]
        if new_targets:
            basis = [dictionaries[i] for i in selected]
            row_pivots = pivots(nmod_mat([[int(value.get(mon, 0)) % args.prime for mon in coordinates]
                                         for value in basis], args.prime))
            rows = [coordinates[i] for i in row_pivots]
            exact = fmpq_mat([[int(value.get(mon, 0)) for value in basis] for mon in rows])
            rhs = fmpq_mat([[int(dictionaries[j].get(mon, 0)) for j in new_targets] for mon in rows])
            coefficients = exact.solve(rhs, algorithm='dixon')
            assert exact*coefficients == rhs
            for j, target in enumerate(new_targets):
                vector = [Fraction(0)]*len(labels)
                vector[target] = Fraction(1)
                for i, column in enumerate(selected):
                    value = coefficients[i, j]
                    vector[column] -= Fraction(int(value.p), int(value.q))
                original_vector = primitive_vector([coefficient*Fraction(representatives[i]['primitive_multiplier'])*parameter_scale(word)
                                                     for coefficient, (i, word) in zip(vector, labels)])
                terms = [[i, list(word), str(coefficient)] for (i, word), coefficient in zip(labels, original_vector) if coefficient]
                denominator = 1
                for _, word, _ in terms:
                    scalar = 1
                    for value, power in zip(parameter_denominators, word):
                        scalar *= value**power
                    denominator = lcm(denominator, scalar)
                full_value = full_ctx.constant(0)
                for i, word, text in terms:
                    scalar = 1
                    for value, power in zip(parameter_denominators, word):
                        scalar *= value**power
                    full_value += int(text)*(denominator//scalar)*full_representatives[i]*full_parameter_word(tuple(word))
                assert not full_value, (degree, target)
                result['relations'].append({'id': len(result['relations']), 'e': degree,
                                            'weight': 6*degree+3, 'terms': terms,
                                            'source_original_ZZ_identity_verified': True})
            del exact, rhs, coefficients
        check = {'e': degree, 'weight': 6*degree+3, 'module_columns': len(labels),
                 'dimension_M': dimension, 'kernel_dimension': len(dependent),
                 'old_ideal_rank_mod': len(old_pivots), 'added_relations': len(new_targets),
                 'seconds': round(monotonic()-block_started, 3)}
        result['relation_checks'].append(check)
        print(check, flush=True)
        save()
    result['complete'] = args.max_weight >= 165
    result['summary'] = {'generators': len(representatives), 'relations': len(result['relations']),
                         'relation_terms': sum(len(row['terms']) for row in result['relations']),
                         'maximum_generator_weight': result['maximum_generator_weight'],
                         'maximum_relation_weight': max(row['weight'] for row in result['relations']),
                         'seconds': round(monotonic()-started, 3)}
    save()
    print(result['summary'], flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--generators', required=True, type=Path)
    parser.add_argument('--parameter-quotient', required=True, type=Path)
    parser.add_argument('--output', required=True, type=Path)
    parser.add_argument('--prime', type=int, default=32003)
    parser.add_argument('--max-weight', type=int, default=165)
    parser.add_argument('--generators-only', action='store_true')
    args = parser.parse_args()
    assert 21 <= args.max_weight <= 165
    run(args)
