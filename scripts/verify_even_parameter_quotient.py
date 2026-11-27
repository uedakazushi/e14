#!/usr/bin/env python3
"""Independently verify QQ spanning bounds for the even P23-module quotient.

Reconstruct all 153 even candidates from the original integer c-polynomials.
Rebuild and rationally certify the saved finite models, then directly evaluate
only the selected parameter-times-word columns and complementary actual words.
Their saved square minors are checked by NumPy integer elimination.  The
producer's recursive images, coordinate projection, rank selection and earlier
seven-form basis certificate are not used.  The independent character DP gives
the dimension h7; h7 independent actual columns therefore suffice for spanning.

The 23 source-polynomial definitions and their seven exact scalar identities
are shared with compute_even_parameter_quotient.source_nullcone_parameters.
QQ model construction and direct tuple-word evaluation are the already
independent routines in verify_fiber_generation.  Model reconstruction may use
at most three spawned workers; word evaluation and minors use integer arithmetic.

A positive quotient codimension is initially a QQ upper bound.  Saved pure-
octic coefficient functionals are also replayed over QQ, using an independently
implemented slice and every parameter times a lower augmented basis certified
by this same replay.  Their nonzero response determinant gives the matching
lower bound.  No dense rank of every possible parameter product is needed.
Exact low-degree dimensions are prior results bound to the input module file.  The old direct
basis SHA is provenance only, not an execution dependency: the two source
inputs and the parameter certificate suffice for this replay.
"""

import argparse
from collections import Counter
from fractions import Fraction
from functools import lru_cache
import json
from pathlib import Path
import time

import numpy as np
import sympy as sp

from compute_even_module import generator_table_binding
from compute_even_parameter_quotient import (SEVEN_INDICES, SEVEN_SCALES,
                                            source_nullcone_parameters)
from verify_fiber_generation import (independent_hilbert, read_json,
                                     multiply_tuple, rebuild_models, reconstruct_candidates,
                                     word_evaluator)
from verify_odd_seven_quotient import determinant_mod


SCHEMA = 'e14-even-P23-module-spanning-v1'


def check_low_representatives(data, module, certificate):
    """Bind the previously proved 210 low classes; do not reprove their rank."""
    metadata = {}
    for record in data['generators']:
        degrees = {sum(m[:6]) for c, m in record['terms']}
        assert len(degrees) == 1
        metadata[record['name']] = (degrees.pop(), record['weight'])
    expected = []
    for row in module['nullcone_module']['rows']:
        for word in row['representatives']:
            assert all(name in metadata for name in word)
            d = sum(metadata[name][0] for name in word)
            weight = sum(metadata[name][1] for name in word)
            assert weight == row['weight'] and weight <= 58
            assert (weight-4*d) % 6 == 0 and weight >= 4*d
            expected.append({'k': weight, 'd': d, 'e': (weight-4*d)//6,
                             'R_word': word})
    assert len(expected) == module['nullcone_module']['module_generators_in_computed_range'] == 210
    assert certificate['low_QQ_module_count'] == 210
    assert certificate['low_QQ_module_representatives'] == expected
    assert sum(r['k'] == 0 for r in expected) == 1
    return Counter((r['d'], r['e']) for r in expected)


def reconstruct_parameters(certificate, prime):
    """Share only the mathematical source definitions, not producer images."""
    all_parameters = source_nullcone_parameters()
    assert len(all_parameters) == 23 and len(set(SEVEN_INDICES)) == 7
    identities = [
        {'seven_index': i, 'P23_index': j, 'scale': str(scale)}
        for i, (j, scale) in enumerate(zip(SEVEN_INDICES, SEVEN_SCALES))]
    assert certificate['seven_parameter_QQ_identities'] == identities
    assert certificate['all_23_source_derivatives_and_T_chart_equalities_checked_QQ'] is True
    parameters, metadata, index_map = [], [], {}
    for index, record in enumerate(all_parameters):
        if index in SEVEN_INDICES:
            continue
        polynomial = {}
        for monomial, coefficient in record['terms']:
            assert int(coefficient.q) % prime
            polynomial[tuple(monomial)] = (
                int(coefficient.p)*pow(int(coefficient.q), -1, prime)) % prime
        assert polynomial
        index_map[index] = len(parameters)
        parameters.append({'d': record['d'], 'e': record['e'], 'poly': polynomial})
        metadata.append({key: record[key] for key in ('name', 'k', 'd', 'e')} |
                        {'parameter_index': index})
    assert len(parameters) == 16 and certificate['parameters'] == metadata
    return parameters, index_map


def checked_word(record, even, d, e):
    assert isinstance(record, list)
    word = tuple(record)
    assert all(type(i) is int and 0 <= i < len(even) for i in word)
    assert word == tuple(sorted(word))
    assert (sum(even[i]['d'] for i in word),
            sum(even[i]['e'] for i in word)) == (d, e)
    return word


def verify_pure_octic_lower_bounds(certificate, even, parameters, index_map, jobs):
    """Replay coefficient functionals on the entire ideal, with new lower bases.

    The lower A7 bases are the augmented actual columns certified in this run.
    Thus completeness does not rely on the old direct-basis provenance file or
    on the producer's list of all ideal products.  The rational substitution is
    a=0, b8=1, b7=0, b4=-15*b6^2/56, with coefficient variables
    (b0,b1,b2,b3,b5,b6).  The shared seven source forms are checked to vanish.
    """
    sections = certificate.get('pure_octic_QQ_certificates', [])
    if not sections:
        return []
    source_parameters = source_nullcone_parameters()
    inverse_index = {position: index for index, position in index_map.items()}
    zero = (0,)*6
    unit = {zero: Fraction(1)}

    def project(terms):
        polynomial = Counter()
        for m, coefficient in terms:
            if any(m[:6]) or m[13]:
                continue
            powers = tuple(m[6+i] for i in (0, 1, 2, 3, 5))+(m[12]+2*m[10],)
            polynomial[powers] += Fraction(coefficient)*Fraction(-15, 56)**m[10]
        return {m: c for m, c in polynomial.items() if c}

    @lru_cache(None)
    def parameter_value(position):
        record = source_parameters[inverse_index[position]]
        return project((m, Fraction(int(c.p), int(c.q))) for m, c in record['terms'])

    @lru_cache(None)
    def candidate_value(index):
        return project(even[index]['poly'].items())

    @lru_cache(None)
    def word_value(word):
        return unit if not word else multiply_tuple(candidate_value(word[0]), word_value(word[1:]))

    @lru_cache(None)
    def column_value(position, word):
        value = word_value(word)
        return value if position is None else multiply_tuple(parameter_value(position), value)

    for index in SEVEN_INDICES:
        assert not project((m, Fraction(int(c.p), int(c.q)))
                           for m, c in source_parameters[index]['terms'])
    by_degree = {(job['d'], job['e']): job for job in jobs}
    audited, seen = [], set()
    for section in sections:
        degree = section['d'], section['e']
        assert degree not in seen and degree in by_degree
        seen.add(degree)
        d, e = degree
        assert d == 0 and section['k'] == 6*e > 58
        target = by_degree[degree]
        upper = target['quotient_dimension_upper_bound_QQ']
        assert section['basis_dimension_QQ'] == target['dimension_A7']
        assert section['quotient_dimension_QQ'] == upper > 0
        assert section['ideal_rank_QQ'] == target['dimension_A7']-upper
        complement = [(position, word) for position, word in target['columns'] if position is None]
        assert section['quotient_basis_words'] == [list(word) for _, word in complement]
        functionals = []
        for entries in section['coefficient_annihilators_QQ']:
            functional = {}
            for powers, text in entries:
                monomial, coefficient = tuple(powers), Fraction(text)
                assert len(monomial) == 6 and all(type(x) is int and x >= 0 for x in monomial)
                assert monomial not in functional and coefficient
                functional[monomial] = coefficient
            assert functional
            functionals.append(functional)
        assert len(functionals) == upper

        def apply(functional, polynomial):
            return sum((coefficient*polynomial.get(monomial, 0)
                        for monomial, coefficient in functional.items()), Fraction(0))

        ideal_products = 0
        for position, parameter in enumerate(parameters):
            if parameter['d'] or parameter['e'] > e:
                continue
            lower_degree = 0, e-parameter['e']
            lower_columns = [(None, ())] if lower_degree == (0, 0) else by_degree[lower_degree]['columns']
            for lower_column in lower_columns:
                polynomial = multiply_tuple(parameter_value(position), column_value(*lower_column))
                assert all(apply(functional, polynomial) == 0 for functional in functionals)
                ideal_products += 1
        assert ideal_products == len(section['all_parameter_products'])
        responses = [[apply(functional, column_value(*column)) for column in complement]
                     for functional in functionals]
        assert responses == [[Fraction(c) for c in row]
                             for row in section['annihilator_values_on_complement']]
        determinant = sp.Matrix([[sp.Rational(c.numerator, c.denominator) for c in row]
                                 for row in responses]).det()
        assert determinant and section['complement_response_rank_QQ'] == upper
        audited.append({'d': d, 'e': e, 'weight': 6*e, 'quotient_dimension_QQ': upper,
                        'all_ideal_products_checked_QQ': ideal_products,
                        'lower_bases': 'augmented actual columns independently certified in this replay',
                        'coefficient_functionals_checked_QQ': len(functionals),
                        'response_determinant_QQ': str(determinant)})
    return audited


def verify(args):
    started = time.monotonic()
    data, generators_hash = read_json(args.generators)
    module, module_hash = read_json(args.module)
    certificate, certificate_hash = read_json(args.certificate)
    assert certificate['schema'] == SCHEMA
    prime = certificate['field_prime']
    maximum, total = certificate['max_weight'], certificate['max_total']
    assert type(prime) is int and sp.isprime(prime) and 2 < prime < 65536
    assert type(maximum) is int and 0 <= maximum <= 136
    assert type(total) is int and 0 <= total <= 29
    binding = generator_table_binding(data['generators'])
    assert data['generator_table_binding'] == module['generator_table_binding'] == binding
    assert certificate['input_binding'] == binding
    inputs = certificate['input_files']
    assert set(inputs) == {'generators', 'module', 'even_direct'}
    assert inputs['generators'] == generators_hash and inputs['module'] == module_hash
    provenance = inputs['even_direct']
    assert isinstance(provenance, str) and len(provenance) == 64
    assert all(c in '0123456789abcdef' for c in provenance)
    even, odd = reconstruct_candidates(data, module)
    assert certificate['candidate_words'] == [g['word'] for g in even]
    assert certificate['candidate_bidegrees'] == [[g['d'], g['e']] for g in even]
    parameters, index_map = reconstruct_parameters(certificate, prime)
    known_low = check_low_representatives(data, module, certificate)
    hilbert = independent_hilbert(maximum, False)
    points = sorted(((d, e) for d in range(total+1) for e in range(total+1-d)
                     if 0 < 4*d+6*e <= maximum),
                    key=lambda point: (4*point[0]+6*point[1], point[0]))
    rows, models = certificate['rows'], certificate['fibers']
    assert [(r['d'], r['e']) for r in rows] == points
    assert certificate['scope_complete'] is True
    assert certificate['target_components_including_unit'] == len(points)+1
    assert models
    width = sum(model['dimension'] for model in models)
    assert certificate['source_coordinate_dimension'] == width
    jobs = []
    for row in rows:
        d, e = row['d'], row['e']
        weight, dimension = 4*d+6*e, hilbert(d, e)
        rank = row['ideal_rank_mod_p']
        assert row['k'] == weight and row['dimension_A7'] == dimension
        assert type(rank) is int and 0 <= rank <= dimension
        upper = dimension-rank
        assert row['quotient_dimension_upper_bound_QQ'] == upper
        assert len(row['selected_ideal_columns']) == rank
        assert len(row['quotient_spanning_words']) == upper
        if weight <= 58:
            assert upper == known_low[d, e] == row['quotient_dimension_QQ_if_known']
        elif upper == 0:
            assert row['quotient_dimension_QQ_if_known'] == 0
        columns = []
        for descriptor in row['selected_ideal_columns']:
            index = descriptor['parameter_index']
            assert type(index) is int and index in index_map
            position = index_map[index]
            parameter = parameters[position]
            word = checked_word(descriptor['candidate_word'], even,
                                d-parameter['d'], e-parameter['e'])
            columns.append((position, word))
        for record in row['quotient_spanning_words']:
            columns.append((None, checked_word(record, even, d, e)))
        assert len(columns) == len(set(columns)) == dimension
        pivots = row['minor_source_rows']
        assert len(pivots) == len(set(pivots)) == dimension
        assert all(type(i) is int and 0 <= i < width for i in pivots)
        determinant = row['minor_determinant_mod_p']
        assert type(determinant) is int and 0 < determinant < prime
        jobs.append({'d': d, 'e': e, 'weight': weight, 'dimension_A7': dimension,
                     'ideal_rank_lower_bound_QQ': rank,
                     'quotient_dimension_upper_bound_QQ': upper,
                     'columns': columns, 'pivots': np.asarray(pivots, dtype=np.int64),
                     'matrix': np.empty((dimension, dimension), dtype=np.uint16),
                     'filled': np.zeros(dimension, dtype=bool),
                     'saved_determinant': determinant})
    upper_sum = 1+sum(job['quotient_dimension_upper_bound_QQ'] for job in jobs)
    assert certificate['quotient_dimension_sum_upper_bound_QQ_including_unit'] == upper_sum
    assert certificate['all_saved_spanning_minors_nonzero'] is True
    global_scope = maximum == 136 and total == 29
    high = [{'d': job['d'], 'e': job['e'], 'k': job['weight'],
             'quotient_dimension_upper_bound_QQ': job['quotient_dimension_upper_bound_QQ']}
            for job in jobs if job['weight'] > 58 and job['quotient_dimension_upper_bound_QQ']]
    assert certificate['positive_high_modular_codimensions'] == high
    assert certificate['global_P23_spanning_proved'] == global_scope
    assert certificate['low_210_generate_globally_proved'] == (global_scope and not high)
    print({'phase': 'independent_input_validation', 'rows': len(rows),
           'selected_columns': sum(j['dimension_A7'] for j in jobs),
           'quotient_dimension_sum_upper_bound_QQ_including_unit': upper_sum,
           'global_scope': global_scope, 'seconds': round(time.monotonic()-started, 3)}, flush=True)

    offset, unique_algebras = 0, 0
    for number, (fiber, unique_algebras) in enumerate(
            rebuild_models(models, prime, args.model_workers), 1):
        dimension = fiber[0]['dimension']
        # The second list supplies arbitrary source-polynomial seeds.  Here
        # they are the 16 even parameters, not odd module generators.
        evaluate, clear = word_evaluator(even, parameters, fiber, prime)
        entries = 0
        for job in jobs:
            locations = np.flatnonzero((job['pivots'] >= offset) &
                                      (job['pivots'] < offset+dimension))
            if not len(locations):
                continue
            local = job['pivots'][locations]-offset
            for j, column in enumerate(job['columns']):
                job['matrix'][locations, j] = evaluate(*column)[local]
            assert not np.any(job['filled'][locations])
            job['filled'][locations] = True
            entries += len(locations)*job['dimension_A7']
        clear()
        offset += dimension
        print({'phase': 'direct_parameter_word_replay', 'model': number,
               'models': len(models), 'chart': fiber[0]['chart'],
               'dimension': dimension, 'minor_entries': entries,
               'seconds': round(time.monotonic()-started, 3)}, flush=True)
    assert offset == width
    audited = []
    for job in jobs:
        assert np.all(job['filled'])
        dimension = job['dimension_A7']
        assert max(1, dimension)*(prime-1)**2 < 2**63
        determinant = determinant_mod(job['matrix'], prime) if dimension else 1
        assert determinant and determinant == job['saved_determinant']
        audited.append({key: job[key] for key in (
            'd', 'e', 'weight', 'dimension_A7', 'ideal_rank_lower_bound_QQ',
            'quotient_dimension_upper_bound_QQ')})
        audited[-1]['determinant_mod_prime'] = determinant
        del job['matrix']
    pure_octic = verify_pure_octic_lower_bounds(certificate, even, parameters, index_map, jobs)
    exact_high = {(row['d'], row['e']): row['quotient_dimension_QQ'] for row in pure_octic}
    all_high_exact = all(exact_high.get((row['d'], row['e'])) ==
                         row['quotient_dimension_upper_bound_QQ'] for row in high)
    exact_global = global_scope and all_high_exact
    if certificate.get('global_P23_minimality_proved'):
        assert exact_global
    maximum_generator_weight = max([0]+[job['weight'] for job in jobs
                                       if job['quotient_dimension_upper_bound_QQ']])
    result = {
        'schema': 'e14-even-P23-module-spanning-independent-replay-v1', 'status': 'PASS',
        'field_prime': prime, 'max_weight': maximum, 'max_total': total,
        'certificate_sha256': certificate_hash,
        'input_files': {'generators': generators_hash, 'module': module_hash},
        'input_binding': binding, 'basis_provenance_sha256': provenance,
        'old_direct_basis_certificate_required': False,
        'original_c_candidates_reconstructed_over_ZZ': {'even': len(even), 'odd': len(odd)},
        'shared_source_definition': 'compute_even_parameter_quotient.source_nullcone_parameters',
        'source_parameters_checked_QQ': 23, 'seven_exact_scalar_identities_checked_QQ': 7,
        'QQ_models_rebuilt_and_certified': len(models),
        'distinct_QQ_algebras_recertified': unique_algebras,
        'all_QQ_model_hashes_matched': True, 'source_coordinate_dimension': width,
        'independent_integer_character_dimensions_checked': True,
        'word_evaluation': 'original-c reconstruction; direct tuple-source parameter and word evaluation',
        'minor_backend': 'independent NumPy integer elimination',
        'producer_recursive_images_or_projection_used': False,
        'all_selected_augmented_minors_nonzero': True,
        'full_parameter_product_ranks_recomputed': False,
        'pure_octic_QQ_annihilator_certificates_replayed': pure_octic,
        'all_positive_high_quotient_dimensions_proved_exact': all_high_exact,
        'known_low_QQ_classes_bound_to_input': 210,
        'low_QQ_independence_recomputed': False,
        'scope_complete': True, 'components_including_unit': len(audited)+1,
        'A7_dimension_sum_including_unit': 1+sum(row['dimension_A7'] for row in audited),
        'selected_ideal_columns': sum(row['ideal_rank_lower_bound_QQ'] for row in audited),
        'quotient_dimension_sum_upper_bound_QQ_including_unit': upper_sum,
        'positive_high_quotient_dimension_upper_bounds_QQ': high,
        'constant_certified_separately': True,
        'global_P23_spanning_criterion_verified': global_scope,
        'global_P23_minimality_verified': exact_global,
        'minimal_P23_generator_count_if_proved': upper_sum if exact_global else None,
        'maximum_P23_generator_weight_if_proved': maximum_generator_weight if exact_global else None,
        'low_210_generate_globally_verified': global_scope and not high,
        'mathematical_dependencies': [
            'A-regularity of the seven forms and their exact inclusion among the 23 forms',
            'inv:even-generation-bound', 'inv:coefficient-total-module-bound',
            'graded Nakayama lemma for the P23 module',
            'known QQ module quotient dimensions through weight 58 (only for low equality)',
        ],
        'minor_determinants': audited, 'seconds': round(time.monotonic()-started, 3),
    }
    Path(args.output).write_text(json.dumps(result, indent=2)+'\n')
    print({key: value for key, value in result.items()
           if key not in ('minor_determinants', 'positive_high_quotient_dimension_upper_bounds_QQ')},
          flush=True)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--generators', required=True)
    parser.add_argument('--module', required=True)
    parser.add_argument('--certificate', required=True)
    parser.add_argument('--output', required=True)
    parser.add_argument('--model-workers', type=int, choices=(1, 2, 3), default=1)
    verify(parser.parse_args())
