#!/usr/bin/env python3
"""Independently verify the complete pure-octic odd P8 module presentation.

No producer is imported.  The parameters are recovered from the original
nine-variable derivation by the independent even-module checker.  Every
relation is expanded over ZZ after removing the common c and substituting
b8=c^2.  The original named source polynomials and current input hashes are
checked.  Character dimensions use a fresh unbounded-monomial count.

Global generation follows from the known 28 even representatives times the
15 pure odd generators: all their degrees are <=19, and the displayed
41 representatives span every source component through that bound.
The d=0 Koszul strand of the known P23 M theorem supplies t1<=165.
Formal relation multiples span each complete kernel through 165.
Generator minimality then follows from the absence of constant matrix
entries.  Relation minimality uses exact QQ ranks of lower relations in
every degree containing new relations, not finite-field quotient dimensions.
"""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
import hashlib
import json
from math import gcd, lcm, prod
from pathlib import Path
from time import monotonic

from flint import fmpz_mat, fmpz_mpoly_ctx, nmod_mat

# This is an independent checker, not either relation producer.
from verify_pure_octic_relations import (
    PARAMETER_DEGREES, PARAMETER_SELECTION, octic_kernel,
    primitive_integer_polynomial, read_json, verify_source_derivative,
)


def character_dimensions(maximum):
    counts = [[0]*(8*maximum+1) for _ in range(maximum+1)]
    counts[0][0] = 1
    for weight in range(9):
        for degree in range(1, maximum+1):
            for index_sum in range(weight, 8*maximum+1):
                counts[degree][index_sum] += counts[degree-1][index_sum-weight]
    return [0]+[counts[e][2*e+1]-counts[e][2*e] for e in range(1, maximum+1)]


def source_binding(source):
    records = []
    for row in source['generators']:
        terms = defaultdict(int)
        for coefficient, monomial in row['terms']:
            assert type(coefficient) is int and coefficient
            assert len(monomial) == 15 and all(type(v) is int and v >= 0 for v in monomial)
            terms[tuple(monomial)] += coefficient
        records.append({'name': row['name'], 'weight': row['weight'],
                        'terms': [[list(m), [c, 1]] for m, c in sorted(terms.items()) if c]})
    records.sort(key=lambda row: (row['name'], row['weight']))
    encoded = json.dumps(records, sort_keys=True, separators=(',', ':'), ensure_ascii=True).encode('ascii')
    return {'schema': 'e14-exact-named-generators-v1', 'count': len(records),
            'sha256': hashlib.sha256(encoded).hexdigest()}


def verify_binary_source(terms, degree, ell):
    derivative = defaultdict(int)
    for powers, coefficient in terms.items():
        assert len(powers) == 9 and all(type(p) is int and p >= 0 for p in powers)
        assert sum(powers) == degree
        assert sum((j-6)*power for j, power in enumerate(powers)) == ell
        for j in range(8):
            if powers[j]:
                shifted = list(powers)
                shifted[j] -= 1
                shifted[j+1] += 1
                derivative[tuple(shifted)] += (j+1)*powers[j]*coefficient
    assert not any(derivative.values())


@lru_cache(None)
def parameter_monomials(degree, position=0):
    if degree < 0:
        return ()
    if position == 8:
        return ((),) if degree == 0 else ()
    return tuple((power,)+tail
                 for power in range(degree//PARAMETER_DEGREES[position]+1)
                 for tail in parameter_monomials(degree-power*PARAMETER_DEGREES[position], position+1))


def pivot_columns(reduced, rank):
    result, column = [], 0
    for row in range(rank):
        while not reduced[row, column]:
            column += 1
        result.append(column)
        column += 1
    return result


def run(args):
    started = monotonic()
    source, source_hash = read_json(args.generators)
    quotient, quotient_hash = read_json(args.parameter_quotient)
    cert, cert_hash = read_json(args.certificate)
    assert cert['schema'] == 'e14-pure-octic-odd-P8-module-v1'
    assert cert['coefficient_ring'] == 'QQ' and cert['complete'] is True
    assert cert['input_files'] == {'generators': source_hash, 'parameter_quotient': quotient_hash}
    binding = source_binding(source)
    assert binding['count'] == 232
    assert binding == cert['input_binding'] == quotient['input_binding']
    assert quotient['global_P23_spanning_proved'] is True
    assert quotient['minimal_P23_generator_count_QQ_if_proved'] == 214

    cctx = fmpz_mpoly_ctx.get(tuple('b'+str(i) for i in range(8))+('c',), 'lex')
    bctx = fmpz_mpoly_ctx.get(tuple('b'+str(i) for i in range(9)), 'lex')
    chart_ctx = fmpz_mpoly_ctx.get(tuple('b'+str(i) for i in range(7)), 'lex')
    source_values, weights, pure_odd = {}, {}, []
    for row in source['generators']:
        assert row['name'] not in weights
        weights[row['name']] = row['weight']
        degrees = {sum(monomial[:6]) for _, monomial in row['terms']}
        assert len(degrees) == 1
        if degrees != {0}:
            continue
        terms = {tuple(m[6:]): coefficient for coefficient, m in row['terms']}
        assert len(terms) == len(row['terms'])
        parity = row['weight'] % 2
        binary = {}
        for m, coefficient in terms.items():
            assert m[-1] % 2 == parity
            assert 6*sum(m[:-1])+3*m[-1] == row['weight']
            powers = m[:-1]+((m[-1]-parity)//2,)
            binary[powers] = coefficient
        degree = (row['weight']-3*parity)//6
        assert row['weight'] == 6*degree+3*parity
        verify_binary_source(binary, degree, -parity)
        source_values[row['name']] = cctx.from_dict(terms)
        if parity:
            pure_odd.append({'R_name': row['name'], 'e': degree, 'weight': row['weight']})
    assert len(pure_odd) == 15 and pure_odd == cert['odd_generators']

    even_words = [tuple(row['R_word']) for row in quotient['low_QQ_module_representatives'] if row['d'] == 0]
    for row in quotient['rows']:
        if row['d'] == 0 and row['k'] > 58:
            even_words.extend(tuple(name for index in word for name in quotient['candidate_words'][index])
                              for word in row['quotient_spanning_words'])
    assert len(even_words) == 28
    global_words = {tuple(sorted(word+(odd['R_name'],))) for word in even_words for odd in pure_odd}
    global_degrees = [(sum(weights[name] for name in word)-3)//6 for word in global_words]
    assert max(global_degrees) == 19

    def chart(value):
        terms = defaultdict(int)
        for powers, coefficient in value.to_dict().items():
            if not powers[7]:
                terms[tuple(int(x) for x in powers[:7])] += int(coefficient)
        terms = {m: c for m, c in terms.items() if c}
        assert terms
        common = gcd(*terms.values())
        return chart_ctx.from_dict({m: c//common for m, c in terms.items()})

    representatives, representative_charts, representative_degrees = [], [], []
    for row in cert['representatives']:
        assert tuple(sorted(row['R_word'])) in global_words
        value = cctx.constant(1)
        for name in row['R_word']:
            assert name in source_values
            value *= source_values[name]
        assert sum(weights[name] for name in row['R_word']) == row['weight'] == 6*row['e']+3
        binary = {}
        for monomial, coefficient in value.to_dict().items():
            assert monomial[-1] % 2 == 1
            binary[tuple(int(x) for x in monomial[:-1])+((int(monomial[-1])-1)//2,)] = int(coefficient)
        verify_binary_source(binary, row['e'], -1)
        value = bctx.from_dict(binary)
        representatives.append(value)
        representative_charts.append(chart(value))
        representative_degrees.append(row['e'])
    assert len(representatives) == 41 and max(representative_degrees) == 11

    parameters, parameter_denominators, parameter_charts = [], [], []
    kernels = {degree: octic_kernel(degree) for degree in sorted(set(PARAMETER_DEGREES))}
    assert len(cert['parameters']) == 8
    for position, ((degree, index), row) in enumerate(zip(PARAMETER_SELECTION, cert['parameters'])):
        assert row['name'] == 'K_'+str(degree)+'_'+str(index)
        assert row['P23_index'] == position+4 and row['e'] == degree and row['weight'] == 6*degree
        expected = kernels[degree][index]
        provided = {tuple(m): Fraction(c) for c, m in row['source_terms']}
        assert len(provided) == len(row['source_terms']) and provided == expected
        verify_source_derivative(expected, degree)
        value, denominator = primitive_integer_polynomial(bctx, expected)
        assert denominator % args.prime
        parameters.append(value)
        parameter_denominators.append(denominator)
        parameter_charts.append(chart(value))

    @lru_cache(None)
    def parameter_power(index, exponent):
        return parameters[index]**exponent

    @lru_cache(maxsize=64)
    def full_parameter_product(exponents):
        value = bctx.constant(1)
        for index, exponent in enumerate(exponents):
            if exponent:
                value *= parameter_power(index, exponent)
        return value

    relation_degrees, term_count, maximum_summand_terms = [], 0, 0
    all_positive = True
    assert [row['id'] for row in cert['relations']] == list(range(len(cert['relations'])))
    for row in cert['relations']:
        degree = row['e']
        assert row['weight'] == 6*degree+3
        relation_degrees.append(degree)
        denominator, content, seen = 1, 0, set()
        for index, exponents, text in row['terms']:
            assert type(index) is int and 0 <= index < len(representatives)
            assert len(exponents) == 8 and all(type(e) is int and e >= 0 for e in exponents)
            assert representative_degrees[index]+sum(e*w for e, w in zip(exponents, PARAMETER_DEGREES)) == degree
            key = index, tuple(exponents)
            assert key not in seen
            seen.add(key)
            coefficient = int(text)
            assert coefficient and str(coefficient) == text
            content = gcd(content, coefficient)
            denominator = lcm(denominator, prod(d**e for d, e in zip(parameter_denominators, exponents)))
            all_positive = all_positive and any(exponents)
        assert content == 1
        actual = bctx.constant(0)
        for index, exponents, text in row['terms']:
            term_denominator = prod(d**e for d, e in zip(parameter_denominators, exponents))
            summand = representatives[index]*full_parameter_product(tuple(exponents))
            maximum_summand_terms = max(maximum_summand_terms, len(summand))
            actual += int(text)*(denominator//term_denominator)*summand
        assert not actual, {'relation': row['id'], 'nonzero_source_terms': len(actual)}
        term_count += len(row['terms'])
        if args.verbose:
            print(json.dumps({'stage': 'source_identity', 'relation': row['id'], 'weight': row['weight'],
                              'seconds': round(monotonic()-started, 3)}), flush=True)
    full_parameter_product.cache_clear()

    @lru_cache(maxsize=2048)
    def chart_product(exponents):
        if not any(exponents):
            return chart_ctx.constant(1)
        index = next(i for i, e in enumerate(exponents) if e)
        reduced = tuple(e-(i == index) for i, e in enumerate(exponents))
        return parameter_charts[index]*chart_product(reduced)

    dimensions = character_dimensions(27)
    assert dimensions[27] == 3568
    generation_checks = []
    for degree in range(20):
        labels = [(i, powers) for i, e in enumerate(representative_degrees)
                  for powers in parameter_monomials(degree-e)]
        values = [(representative_charts[i]*chart_product(powers)).to_dict() for i, powers in labels]
        coordinates = sorted(set().union(*(value.keys() for value in values))) if values else []
        if labels:
            matrix = nmod_mat([[int(value.get(m, 0)) % args.prime for value in values]
                               for m in coordinates], args.prime)
            rank = matrix.rank()
            del matrix
        else:
            rank = 0
        assert rank == dimensions[degree], (degree, rank, dimensions[degree])
        generation_checks.append({'e': degree, 'weight': 6*degree+3, 'columns': len(labels),
                                  'rank_mod_prime': rank, 'character_dimension': dimensions[degree]})
        if args.verbose:
            print(json.dumps({'stage': 'global_generation', **generation_checks[-1],
                              'seconds': round(monotonic()-started, 3)}), flush=True)
    chart_product.cache_clear()

    # All formal relations are known exact kernel elements.  Once generation
    # is global, the kernel dimension is columns minus the character dimension.
    # A rank of this size in any formal coefficient projection proves equality.
    relation_checks, minimal_relation_counts = [], {}
    for degree in range(28):
        labels = [(i, powers) for i, e in enumerate(representative_degrees)
                  for powers in parameter_monomials(degree-e)]
        label_lookup = {label: j for j, label in enumerate(labels)}
        kernel_dimension = len(labels)-dimensions[degree]
        assert kernel_dimension >= 0
        rows, lower_indices = [], []
        for relation in cert['relations']:
            for multiplier in parameter_monomials(degree-relation['e']):
                value = defaultdict(int)
                for index, powers, text in relation['terms']:
                    target = tuple(a+b for a, b in zip(multiplier, powers))
                    value[label_lookup[index, target]] += int(text)
                value = {j: c for j, c in value.items() if c}
                if relation['e'] < degree:
                    lower_indices.append(len(rows))
                rows.append(value)
        new_count = sum(e == degree for e in relation_degrees)
        old_QQ_rank = None
        if rows:
            matrix = nmod_mat([[row.get(j, 0) % args.prime for j in range(len(labels))]
                               for row in rows], args.prime)
            if new_count:
                reduced, rank = matrix.rref()
                assert rank == kernel_dimension, (degree, rank, kernel_dimension)
                columns = pivot_columns(reduced, rank)
                del reduced, matrix
                exact_lower = fmpz_mat([[rows[i].get(j, 0) for j in columns] for i in lower_indices]) if lower_indices else None
                old_QQ_rank = exact_lower.rank() if exact_lower is not None else 0
                assert old_QQ_rank <= kernel_dimension
                minimal_relation_counts[degree] = kernel_dimension-old_QQ_rank
                del exact_lower
            else:
                rank = matrix.rank()
                del matrix
                assert rank == kernel_dimension, (degree, rank, kernel_dimension)
        else:
            rank = 0
            assert kernel_dimension == 0
        check = {'e': degree, 'weight': 6*degree+3, 'module_columns': len(labels),
                 'dimension_M': dimensions[degree], 'kernel_dimension': kernel_dimension,
                 'relation_multiple_rows': len(rows), 'full_relation_rank_mod_prime': rank,
                 'new_relations': new_count, 'lower_relations_rank_QQ': old_QQ_rank,
                 'minimal_new_relations_QQ': minimal_relation_counts.get(degree)}
        relation_checks.append(check)
        if args.verbose:
            print(json.dumps({'stage': 'complete_kernel', **check,
                              'seconds': round(monotonic()-started, 3)}), flush=True)
    beta1 = Counter(relation_degrees)
    relation_minimality = all(minimal_relation_counts[e] == count for e, count in beta1.items())
    assert all_positive, 'Complete presentation contains a constant coefficient: generator minimality needs more work.'
    assert relation_minimality, {'provided': dict(beta1), 'minimal': minimal_relation_counts}
    result = {
        'schema': 'e14-pure-octic-odd-P8-independent-check-v1', 'status': 'PASS',
        'input_files': {'generators': source_hash, 'parameter_quotient': quotient_hash},
        'certificate_decompressed_sha256': cert_hash, 'input_binding': binding,
        'producer_imported': False, 'producer_ranks_used': False,
        'source_ring_after_removing_c': 'ZZ[b0,...,b8]',
        'all_source_relations_exactly_expanded': True,
        'source_gradings_and_D_derivatives_checked': True,
        'parameters_reconstructed_by_independent_QQ_D_kernel': True,
        'maximum_expanded_summand_terms': maximum_summand_terms,
        'independent_character_dimensions': dimensions,
        'global_known_generating_products': 28*15,
        'distinct_global_generating_words': len(global_words),
        'global_generating_products_max_weight': 117,
        'generation_checks': generation_checks,
        'theoretical_first_relation_bound_from_P23_d0_Koszul_strand': 165,
        'all_kernel_components_verified_through_weight': 165,
        'relation_checks': relation_checks,
        'generator_minimality_from_complete_positive_degree_relations': True,
        'relation_minimality_from_exact_QQ_lower_relation_ranks': relation_minimality,
        'minimal_P8_generators': len(representatives), 'minimal_P8_relations': len(cert['relations']),
        'relation_terms': term_count,
        'generator_degree_counts': dict(sorted(Counter(representative_degrees).items())),
        'relation_degree_counts': dict(sorted(beta1.items())),
        'maximum_generator_weight': 6*max(representative_degrees)+3,
        'maximum_relation_weight': 6*max(relation_degrees)+3,
        'prime': args.prime, 'seconds': round(monotonic()-started, 3),
    }
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(result, ensure_ascii=False, indent=2)+'\n')
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--generators', required=True, type=Path)
    parser.add_argument('--parameter-quotient', required=True, type=Path)
    parser.add_argument('--certificate', required=True, type=Path)
    parser.add_argument('--output', type=Path)
    parser.add_argument('--prime', type=int, default=32003)
    parser.add_argument('--verbose', action='store_true')
    print(json.dumps(run(parser.parse_args())), flush=True)
