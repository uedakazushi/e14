#!/usr/bin/env python3
"""All A_g-linear relations between the fifteen pure-octic odd generators.

Coefficient spaces are reduced to exact-character-dimensional bases of A_g
before computing kernels.  Modular arithmetic only selects minors and old
relation complements; new coefficients are solved over QQ and checked in
the original nine-variable integer source.  The all-degree stopping bound
comes from the complete P8 presentation and polynomial-presentation change.
"""

import argparse
import hashlib
import json
from collections import defaultdict
from functools import lru_cache
from math import gcd, lcm
from pathlib import Path
from time import monotonic

import numpy as np
from flint import fmpq_mat, fmpz_mpoly_ctx, nmod_mat

from compute_boundary_module import derivative
from compute_even_module import generator_table_binding
from compute_pure_octic_algebra import pivots
from odd_product_presentation import BatchedColumnBasis
from verify_odd_quotient_dimensions import odd_bigraded_dimension
from verify_parity_completion import even_bigraded_dimension


def run(args):
    started = monotonic()
    source = json.loads(args.generators.read_text())
    module = json.loads(args.module.read_text())
    odd_parameters = json.loads(args.odd_parameter_certificate.read_text())
    binding = generator_table_binding(source['generators'])
    assert binding == module['generator_table_binding'] == odd_parameters['input_binding']
    assert odd_parameters['complete'] and odd_parameters['global_P8_generation_verified']
    assert odd_parameters['input_files']['generators'] == hashlib.sha256(args.generators.read_bytes()).hexdigest()
    all_words = [word for row in module['algebra_indecomposable_rows'] for word in row['representatives']]
    full_ctx = fmpz_mpoly_ctx.get(tuple('b'+str(i) for i in range(8))+('c',), 'lex')
    chart_ctx = fmpz_mpoly_ctx.get(tuple('b'+str(i) for i in range(7)), 'lex')
    full, chart, weights = {}, {}, {}
    for generator in source['generators']:
        if any(any(m[:6]) for _, m in generator['terms']):
            continue
        coefficients, reduced, dp = defaultdict(int), defaultdict(int), defaultdict(int)
        for coefficient, monomial in generator['terms']:
            assert type(coefficient) is int and coefficient
            assert len(monomial) == 15 and all(type(x) is int and x >= 0 for x in monomial)
            assert sum(x*w for x, w in zip(monomial, [4]*6+[6]*8+[3])) == generator['weight']
            assert sum(x*w for x, w in zip(monomial, list(range(-4, 2))+list(range(-6, 2))+[1])) == 0
            coefficients[tuple(monomial[6:])] += coefficient
            if not monomial[13]:
                reduced[tuple(monomial[6:13])] += coefficient
            for mon, scalar in derivative(monomial).items():
                dp[mon] += coefficient*scalar
        assert not any(dp.values())
        name = generator['name']
        full[name] = full_ctx.from_dict(dict(coefficients))
        chart[name] = chart_ctx.from_dict(dict(reduced))
        weights[name] = generator['weight']
    even_indices = [i for i, word in enumerate(all_words) if all(name in full for name in word)]
    even_words = [all_words[i] for i in even_indices]
    odd_names = [generator['name'] for generator in source['generators']
                 if generator['weight'] % 2 and generator['name'] in full]
    assert len(even_words) == 21 and len(odd_names) == 15
    even_values, even_chart, even_degrees = [], [], []
    for word in even_words:
        f, c, weight = full_ctx.constant(1), chart_ctx.constant(1), 0
        for name in word:
            f *= full[name]
            c *= chart[name]
            weight += weights[name]
        even_values.append(f)
        even_chart.append(c)
        even_degrees.append(weight//6)
    odd_degrees = [(weights[name]-3)//6 for name in odd_names]
    assert max(even_degrees) == 9
    t0 = odd_parameters['summary']['maximum_generator_weight']
    t1 = odd_parameters['summary']['maximum_relation_weight']
    bound = max(t1, t0+54)
    assert bound <= 165 and bound % 6 == 3
    max_weight = args.max_weight or bound
    assert max_weight <= bound

    @lru_cache(None)
    def monomials(degree, start=0):
        if degree < 0:
            return ()
        if degree == 0:
            return ((),)
        return tuple((i,)+rest for i in range(start, 21) if even_degrees[i] <= degree
                     for rest in monomials(degree-even_degrees[i], i))

    @lru_cache(maxsize=2048)
    def chart_word(word):
        return chart_ctx.constant(1) if not word else even_chart[word[0]]*chart_word(word[1:])

    @lru_cache(maxsize=256)
    def full_word(word):
        return full_ctx.constant(1) if not word else even_values[word[0]]*full_word(word[1:])

    models = {}

    def even_model(degree):
        if degree in models:
            return models[degree]
        words = monomials(degree)
        polynomials = [chart_word(word).to_dict() for word in words]
        coordinates = sorted(set().union(*(value.keys() for value in polynomials)))
        dimension = even_bigraded_dimension(0, degree)
        if not dimension:
            assert not words
            model = {'words': (), 'word_lookup': {}, 'basis_words': (),
                     'coordinates': np.zeros((0, 0), dtype=np.int64)}
        else:
            matrix = nmod_mat([[int(value.get(mon, 0)) % args.prime for value in polynomials]
                               for mon in coordinates], args.prime)
            selected = pivots(matrix)
            assert len(selected) == dimension
            basis = [polynomials[i] for i in selected]
            selected_rows = pivots(nmod_mat([[int(value.get(mon, 0)) % args.prime for mon in coordinates]
                                             for value in basis], args.prime))
            rows = [coordinates[i] for i in selected_rows]
            square = nmod_mat([[int(value.get(mon, 0)) % args.prime for value in basis]
                               for mon in rows], args.prime)
            all_minor = nmod_mat([[int(value.get(mon, 0)) % args.prime for value in polynomials]
                                  for mon in rows], args.prime)
            coefficients = square.inv()*all_minor
            assert square*coefficients == all_minor
            model = {'words': words, 'word_lookup': {word: i for i, word in enumerate(words)},
                     'basis_words': tuple(words[i] for i in selected),
                     'coordinates': np.array(coefficients.tolist(), dtype=np.int64).T}
        models[degree] = model
        return model

    result = {'schema': 'e14-pure-octic-odd-Ag-module-v1', 'coefficient_ring': 'QQ',
              'input_files': {name: hashlib.sha256(path.read_bytes()).hexdigest()
                              for name, path in [('generators', args.generators), ('module', args.module),
                                                 ('odd_parameter_certificate', args.odd_parameter_certificate)]},
              'input_binding': binding, 'even_global_indices': even_indices, 'candidate_words': even_words,
              'even_weights': [6*e for e in even_degrees], 'odd_generators': odd_names,
              'odd_weights': [weights[name] for name in odd_names],
              'theoretical_relation_bound': bound, 'P8_t0': t0, 'P8_t1': t1,
              'max_weight': max_weight, 'prime_for_selection': args.prime,
              'coefficient_bases': [], 'relations': [], 'degree_checks': [],
              'complete': False, 'minimality_claimed': False}

    def save():
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(result, separators=(',', ':'))+'\n')

    for degree in range((max_weight-3)//6+1):
        block_started = monotonic()
        labels = [(i, word) for i, e in enumerate(odd_degrees) if degree >= e
                  for word in even_model(degree-e)['basis_words']]
        values = [(chart[odd_names[i]]*chart_word(word)).to_dict() for i, word in labels]
        coordinates = sorted(set().union(*(value.keys() for value in values)))
        dimension = odd_bigraded_dimension(0, degree)
        matrix = nmod_mat([[int(value.get(mon, 0)) % args.prime for value in values]
                           for mon in coordinates], args.prime) if coordinates else None
        selected = pivots(matrix) if matrix is not None else []
        assert len(selected) == dimension, (degree, len(selected), dimension)
        selected_set = set(selected)
        dependent = [i for i in range(len(labels)) if i not in selected_set]
        dependent_lookup = {column: j for j, column in enumerate(dependent)}
        offsets, offset = {}, 0
        for i, e in enumerate(odd_degrees):
            if degree < e:
                continue
            model = even_model(degree-e)
            positions, local_columns = [], []
            for j in range(len(model['basis_words'])):
                if offset+j in dependent_lookup:
                    positions.append(dependent_lookup[offset+j])
                    local_columns.append(j)
            offsets[i] = (np.array(positions, dtype=np.int64), np.array(local_columns, dtype=np.int64))
            offset += len(model['basis_words'])
        assert offset == len(labels)
        echelon = BatchedColumnBasis(len(dependent), args.prime, True)
        incoming, old_count = [], 0
        if dependent:
            for relation in result['relations']:
                difference = degree-relation['e']
                if difference < 0:
                    continue
                for multiplier in even_model(difference)['basis_words']:
                    row = np.zeros(len(dependent), dtype=np.int64)
                    for coefficient, odd_index, word in relation['terms']:
                        positions, local_columns = offsets[odd_index]
                        if not len(positions):
                            continue
                        model = even_model(degree-odd_degrees[odd_index])
                        target = tuple(sorted(tuple(word)+multiplier))
                        index = model['word_lookup'][target]
                        vector = model['coordinates'][index, local_columns]
                        row[positions] += (coefficient % args.prime)*vector
                    row %= args.prime
                    incoming.append(row)
                    old_count += 1
                    if len(incoming) == args.batch_size:
                        echelon.insert(incoming)
                        incoming = []
            if incoming:
                echelon.insert(incoming)
        old_rank = echelon.rank
        old_pivots = set(echelon.pivots)
        new_targets = [column for i, column in enumerate(dependent) if i not in old_pivots]
        del echelon, incoming
        if new_targets:
            basis = [values[i] for i in selected]
            selected_rows = pivots(nmod_mat([[int(value.get(mon, 0)) % args.prime for mon in coordinates]
                                             for value in basis], args.prime))
            rows = [coordinates[i] for i in selected_rows]
            exact = fmpq_mat([[int(value.get(mon, 0)) for value in basis] for mon in rows])
            rhs = fmpq_mat([[int(values[j].get(mon, 0)) for j in new_targets] for mon in rows])
            coefficients = exact.solve(rhs, algorithm='dixon')
            assert exact*coefficients == rhs
            for j, target in enumerate(new_targets):
                nonzero = [(coefficients[i, j], labels[selected[i]]) for i in range(dimension)
                           if coefficients[i, j]]
                denominator = lcm(*(int(c.denominator) for c, _ in nonzero))
                odd_index, word = labels[target]
                terms = [[denominator, odd_index, list(word)]]
                terms += [[-int(coefficient*denominator), index, list(w)]
                          for coefficient, (index, w) in nonzero]
                common = gcd(*(abs(coefficient) for coefficient, _, _ in terms))
                terms = [[coefficient//common, index, word] for coefficient, index, word in terms]
                actual = full_ctx.constant(0)
                for coefficient, index, word in terms:
                    actual += coefficient*full[odd_names[index]]*full_word(tuple(word))
                assert not actual, (degree, target)
                result['relations'].append({'e': degree, 'weight': 6*degree+3, 'terms': terms,
                                            'original_source_ZZ_identity_verified': True})
            del exact, rhs, coefficients
        check = {'e': degree, 'weight': 6*degree+3, 'free_A_dimension': len(labels),
                 'dimension_M': dimension, 'kernel_dimension': len(dependent),
                 'old_relation_products': old_count, 'old_ideal_rank_mod': old_rank,
                 'added_relations': len(new_targets), 'seconds': round(monotonic()-block_started, 3)}
        assert old_rank+len(new_targets) == len(dependent)
        result['degree_checks'].append(check)
        print(check, flush=True)
        save()
    result['coefficient_bases'] = [{'e': degree, 'words': [list(word) for word in model['basis_words']]}
                                   for degree, model in sorted(models.items())]
    result['complete'] = max_weight == bound
    result['summary'] = {'relations': len(result['relations']),
                         'relation_terms': sum(len(row['terms']) for row in result['relations']),
                         'maximum_relation_weight': max(row['weight'] for row in result['relations']),
                         'seconds': round(monotonic()-started, 3)}
    save()
    print(result['summary'], flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--generators', type=Path, required=True)
    parser.add_argument('--module', type=Path, required=True)
    parser.add_argument('--odd-parameter-certificate', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--max-weight', type=int, default=0)
    parser.add_argument('--prime', type=int, default=32003)
    parser.add_argument('--batch-size', type=int, default=128)
    args = parser.parse_args()
    run(args)
