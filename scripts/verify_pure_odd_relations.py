#!/usr/bin/env python3
"""Independent verification of all A_g-linear relations of M_g.

Every relation is expanded in the original integer source.  Coefficient
bases are reconstructed in all nine source variables, without the
producer's seven-variable chart, and their ranks are checked against an
independent partition calculation.  All relation multiples are ranked in
the full free A_g-module, without using producer kernel pivots.
Completeness in every degree uses the proved P8 bound via presentation
change; no Cohen--Macaulay hypothesis on M_g is used.
"""
import argparse
from collections import Counter, defaultdict
from functools import lru_cache
import hashlib
import json
from pathlib import Path
from time import monotonic

import numpy as np
from flint import fmpz_mpoly_ctx, nmod_mat


def pivots(matrix):
    reduced, rank = matrix.rref()
    result, start = [], 0
    for row in range(rank):
        while not reduced[row, start]:
            start += 1
        result.append(start)
        start += 1
    return result


def dimensions(maximum):
    counts = [[0]*(8*maximum+1) for _ in range(maximum+1)]
    counts[0][0] = 1
    for coefficient in range(9):
        for degree in range(1, maximum+1):
            for index in range(coefficient, 8*degree+1):
                counts[degree][index] += counts[degree-1][index-coefficient]
    even = [row[2*e]-(row[2*e-1] if e else 0) for e, row in enumerate(counts)]
    odd = [0]+[counts[e][2*e+1]-counts[e][2*e] for e in range(1, maximum+1)]
    return even, odd


def verify(args):
    started = monotonic()
    source, module, parameters, certificate = [json.loads(path.read_text()) for path in
                                               (args.generators, args.module, args.odd_parameter_certificate, args.certificate)]
    assert certificate['schema'] == 'e14-pure-octic-odd-Ag-module-v1'
    assert certificate['complete'] and parameters['complete']
    for key, path in [('generators', args.generators), ('module', args.module),
                      ('odd_parameter_certificate', args.odd_parameter_certificate)]:
        assert certificate['input_files'][key] == hashlib.sha256(path.read_bytes()).hexdigest()
    t0 = max(row['weight'] for row in parameters['representatives'])
    t1 = max(row['weight'] for row in parameters['relations'])
    bound = max(t1, t0+54)
    assert bound == certificate['theoretical_relation_bound'] == certificate['max_weight']
    assert certificate['P8_t0'] == t0 and certificate['P8_t1'] == t1
    maximum = (bound-3)//6
    even_dims, odd_dims = dimensions(maximum)

    ctx = fmpz_mpoly_ctx.get(tuple('b'+str(i) for i in range(8))+('c',), 'lex')
    raw, weights, canonical = {}, {}, []
    for generator in source['generators']:
        name, weight = generator['name'], generator['weight']
        assert name not in weights
        terms = defaultdict(int)
        for coefficient, powers in generator['terms']:
            assert type(coefficient) is int and coefficient
            assert len(powers) == 15 and all(type(n) is int and n >= 0 for n in powers)
            assert sum(n*w for n, w in zip(powers, [4]*6+[6]*8+[3])) == weight
            assert sum(n*w for n, w in zip(powers, list(range(-4, 2))+list(range(-6, 2))+[1])) == 0
            terms[tuple(powers)] += coefficient
        terms = {m: c for m, c in terms.items() if c}
        canonical.append({'name': name, 'weight': weight,
                          'terms': [[list(m), [c, 1]] for m, c in sorted(terms.items())]})
        weights[name] = weight
        if all(not any(m[:6]) for m in terms):
            pure_terms = {m[6:]: c for m, c in terms.items()}
            derivative = defaultdict(int)
            for powers, coefficient in pure_terms.items():
                for i in range(8):
                    if powers[i]:
                        target = list(powers)
                        target[i] -= 1
                        target[i+1 if i < 7 else 8] += 1 if i < 7 else 2
                        derivative[tuple(target)] += coefficient*powers[i]*(i+1)
            assert not any(derivative.values())
            raw[name] = ctx.from_dict(pure_terms)
    canonical.sort(key=lambda item: (item['name'], item['weight']))
    binding = {'schema': 'e14-exact-named-generators-v1', 'count': len(canonical),
               'sha256': hashlib.sha256(json.dumps(canonical, sort_keys=True, separators=(',', ':'),
                                                   ensure_ascii=True).encode('ascii')).hexdigest()}
    assert binding == certificate['input_binding'] == parameters['input_binding'] == module['generator_table_binding']
    all_words = [word for row in module['algebra_indecomposable_rows'] for word in row['representatives']]
    indices = [i for i, word in enumerate(all_words) if all(name in raw for name in word)]
    words = [all_words[i] for i in indices]
    odd_names = [generator['name'] for generator in source['generators']
                 if generator['weight'] % 2 and generator['name'] in raw]
    assert len(words) == 21 and len(odd_names) == 15
    assert indices == certificate['even_global_indices'] and words == certificate['candidate_words']
    assert odd_names == certificate['odd_generators']
    degrees = tuple(sum(weights[name] for name in word)//6 for word in words)
    odd_degrees = tuple((weights[name]-3)//6 for name in odd_names)
    assert [6*e for e in degrees] == certificate['even_weights']
    assert [weights[name] for name in odd_names] == certificate['odd_weights']
    values = []
    for word in words:
        value = ctx.constant(1)
        for name in word:
            value *= raw[name]
        values.append(value)

    @lru_cache(maxsize=256)
    def source_word(word):
        return ctx.constant(1) if not word else values[word[0]]*source_word(word[1:])

    @lru_cache(None)
    def exponent_words(degree, position=0):
        if degree < 0:
            return ()
        if position == 21:
            return ((),) if degree == 0 else ()
        return tuple((power,)+tail for power in range(degree//degrees[position]+1)
                     for tail in exponent_words(degree-power*degrees[position], position+1))

    proposed = {row['e']: tuple(tuple(word) for word in row['words']) for row in certificate['coefficient_bases']}
    assert len(proposed) == len(certificate['coefficient_bases'])
    models = {}

    def model(degree):
        if degree in models:
            return models[degree]
        basis_words = proposed[degree]
        assert len(set(basis_words)) == len(basis_words) == even_dims[degree]
        for word in basis_words:
            assert tuple(sorted(word)) == word and all(0 <= i < 21 for i in word)
            assert sum(degrees[i] for i in word) == degree
        if not basis_words:
            models[degree] = {'basis': (), 'lookup': {}, 'coordinates': np.zeros((0, 0), dtype=np.int64)}
            return models[degree]
        basis = [source_word(word).to_dict() for word in basis_words]
        coordinates = sorted(set().union(*(value.keys() for value in basis)))
        transpose = nmod_mat([[int(value.get(mon, 0)) % 32003 for mon in coordinates]
                              for value in basis], 32003)
        rows = [coordinates[j] for j in pivots(transpose)]
        assert len(rows) == even_dims[degree]
        square = nmod_mat([[int(value.get(mon, 0)) % 32003 for value in basis] for mon in rows], 32003)
        all_words = [tuple(i for i, power in enumerate(exponents) for _ in range(power))
                     for exponents in exponent_words(degree)]
        minor = nmod_mat(len(rows), len(all_words), 32003)
        for column, word in enumerate(all_words):
            polynomial = source_word(word).to_dict()
            for row, mon in enumerate(rows):
                minor[row, column] = int(polynomial.get(mon, 0)) % 32003
        coefficients = square.inv()*minor
        assert square*coefficients == minor
        models[degree] = {'basis': basis_words, 'lookup': {word: i for i, word in enumerate(all_words)},
                           'coordinates': np.array(coefficients.tolist(), dtype=np.int64).T}
        return models[degree]

    relations, relation_counts, total_terms = [], Counter(), 0
    for relation in certificate['relations']:
        degree, weight = relation['e'], relation['weight']
        assert weight == 6*degree+3 and 0 <= degree <= maximum
        actual, seen = ctx.constant(0), set()
        for coefficient, index, word in relation['terms']:
            assert type(coefficient) is int and coefficient
            assert type(index) is int and 0 <= index < 15
            assert word == sorted(word) and all(type(i) is int and 0 <= i < 21 for i in word)
            assert odd_degrees[index]+sum(degrees[i] for i in word) == degree
            assert (index, tuple(word)) not in seen
            seen.add((index, tuple(word)))
            actual += coefficient*raw[odd_names[index]]*source_word(tuple(word))
        assert seen and not actual
        relations.append(relation)
        relation_counts[weight] += 1
        total_terms += len(relation['terms'])
    checks = []
    for degree in range(maximum+1):
        block_started = monotonic()
        offsets, width = {}, 0
        for i, odd_degree in enumerate(odd_degrees):
            if degree >= odd_degree:
                offsets[i] = width
                width += len(model(degree-odd_degree)['basis'])
        products = [(relation, multiplier) for relation in relations if relation['e'] <= degree
                    for multiplier in model(degree-relation['e'])['basis']]
        matrix = nmod_mat(len(products), width, 32003)
        for row_index, (relation, multiplier) in enumerate(products):
            row = np.zeros(width, dtype=np.int64)
            for coefficient, index, word in relation['terms']:
                coefficients = model(degree-odd_degrees[index])
                target = tuple(sorted(tuple(word)+multiplier))
                vector = coefficients['coordinates'][coefficients['lookup'][target]]
                offset = offsets[index]
                row[offset:offset+len(vector)] += (coefficient % 32003)*vector
            row %= 32003
            for column in np.flatnonzero(row):
                matrix[row_index, int(column)] = int(row[column])
        rank = matrix.rank()
        assert rank == width-odd_dims[degree], (degree, rank, width, odd_dims[degree])
        row = {'e': degree, 'weight': 6*degree+3, 'free_A_dimension': width,
               'dimension_M': odd_dims[degree], 'relation_products': len(products),
               'rank_mod_32003': rank, 'seconds': round(monotonic()-block_started, 3)}
        checks.append(row)
        print(row, flush=True)
        del matrix
    result = {'status': 'PASS', 'schema': 'e14-pure-octic-odd-Ag-independent-check-v1',
              'certificate_sha256': hashlib.sha256(args.certificate.read_bytes()).hexdigest(),
              'input_files': certificate['input_files'], 'input_binding': binding,
              'generators': 15, 'relations': len(relations), 'relation_terms': total_terms,
              'maximum_relation_weight': max(relation_counts),
              'checked_through_weight': bound, 'complete_kernel_in_checked_degrees': True,
              'original_source_ZZ_identities_verified': True,
              'coefficient_bases_rebuilt_in_full_nine_variable_source': True,
              'producer_chart_or_module_pivots_used': False,
              'all_degree_input': 'complete P8 presentation and polynomial-presentation-change bound',
              'theoretical_bound_proved_by_this_script': False, 'minimality_QQ_verified': False,
              'degree_checks': checks, 'seconds': round(monotonic()-started, 3)}
    args.output.write_text(json.dumps(result, indent=2)+'\n')
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--generators', required=True, type=Path)
    parser.add_argument('--module', required=True, type=Path)
    parser.add_argument('--odd-parameter-certificate', required=True, type=Path)
    parser.add_argument('--certificate', required=True, type=Path)
    parser.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()
    print(json.dumps(verify(args)), flush=True)
