#!/usr/bin/env python3
"""Compressed P23-module calculations using the certified seven-form bases.

For each bidegree, a full minor of parameter products plus actual quotient
representatives certifies spanning over QQ.  A modular ideal rank is only a
lower bound for its rational rank: positive reported quotient dimensions are
upper bounds unless an independent QQ dimension is already known.  A zero
upper bound does certify vanishing.  No relation coefficients are lifted by
this script, and quotient identities are not asserted as source identities.
"""

import argparse
from collections import Counter
from functools import lru_cache
import gzip
import hashlib
import json
from pathlib import Path
import tempfile
import time

import numpy as np
import sympy as sp

from compute_boundary_module import as_t
from compute_even_module import (binary_power, nullcone_equations,
                                 source_transvectant)
from compute_even_quotient import Quotient, enc, source_generators, variables
from compute_even_fiber_generation import (DenseImageEchelon, FiberProducts,
                                           determinant_mod, proposed_word_images,
                                           write_certificate)
from verify_nullcone import octic_kernels, transvectant
from verify_source_quotient import seven_source_equations


SEVEN_INDICES = (0, 12, 1, 4, 13, 18, 21)
SEVEN_SCALES = (sp.Rational(1, 5), 36, sp.Rational(1, 25),
                sp.Rational(1, 56), 10080, 5760, 40320)


def read_json(path):
    raw = Path(path).read_bytes()
    payload = gzip.decompress(raw) if str(path).endswith('.gz') else raw
    return json.loads(payload), hashlib.sha256(payload).hexdigest()


@lru_cache(None)
def source_nullcone_parameters():
    """The original 23 source equations, before the T-chart specialization.

    The raw formulas use the same elementary constructions as the existing
    exact bounded calculator.  We separately compare every T-chart image,
    verify its source D derivative and grading, and check all seven scalar
    identities over QQ before using the seven-form quotient.
    """
    a, b = variables[:6], variables[6:]
    result = []

    def append(name, weight, expression):
        expression = sp.expand(expression)
        polynomial = sp.Poly(expression, *variables, domain=sp.QQ)
        degrees = {(sum(m[:6]), sum(m[6:])) for m, c in polynomial.terms()}
        assert len(degrees) == 1
        d, e = degrees.pop()
        assert 4*d+6*e == weight
        derivative = {}
        for m, c in polynomial.terms():
            assert sum(m[i]*(i-4) for i in range(6)) + sum(m[6+j]*(j-6) for j in range(9)) == 0
            for i, exponent in enumerate(m):
                if not exponent or i in (5, 14):
                    continue
                n = list(m)
                n[i] -= 1
                n[i+1] += 1
                coefficient = exponent*(i+1 if i < 6 else i-5)*c
                derivative[tuple(n)] = derivative.get(tuple(n), 0)+coefficient
        assert not any(derivative.values()), name
        result.append({'name': name, 'k': weight, 'd': d, 'e': e,
                       'expression': expression, 'terms': polynomial.terms()})

    shift = a[4]/(5*a[5])
    for r in range(2, 6):
        expression = sp.cancel(a[5]**(r-1)*sum(
            sp.binomial(i, 5-r)*a[i]*(-shift)**(i-5+r)
            for i in range(5-r, 6)))
        append('Q'+str(r), 4*r, expression)
    kernels, dimensions = octic_kernels(b)
    selected = {2: [0], 3: [1], 4: [3], 5: [1, 4], 6: [9], 7: [11, 12]}
    offset = 0
    for degree, count in zip(range(2, 8), dimensions):
        for index in selected[degree]:
            append(f'K_{degree}_{index}', 6*degree, kernels[offset+index])
        offset += count
    fcoeff, gcoeff = list(reversed(a)), list(reversed(b))
    for n in range(1, 7):
        append('M'+str(n), 4*n+6,
               source_transvectant(binary_power(fcoeff, n, n+2), 5*n,
                                   gcoeff, 8, n+2))
    u, v = sp.symbols('u v')
    g = sum(b[i]*u**i*v**(8-i) for i in range(9))
    h = sp.Poly(transvectant(g, g, 2, u, v), u, v)
    hcoeff = [h.coeff_monomial(u**(12-i)*v**i) for i in range(13)]
    ghcoeff = [sp.expand(sum(gcoeff[j]*hcoeff[i-j]
                            for j in range(max(0, i-12), min(8, i)+1)))
               for i in range(6)]
    specifications = [
        ('FG2', 16, fcoeff, 5, binary_power(gcoeff, 2, 5), 16, 5),
        ('F2G3', 26, binary_power(fcoeff, 2, 8), 10, binary_power(gcoeff, 3, 8), 24, 8),
        ('FH2', 28, fcoeff, 5, binary_power(hcoeff, 2, 5), 24, 5),
        ('FGH', 22, fcoeff, 5, ghcoeff, 20, 5),
        ('FH', 16, fcoeff, 5, hcoeff, 12, 3),
    ]
    for name, weight, left, ld, right, rd, order in specifications:
        append(name, weight, source_transvectant(left, ld, right, rd, order))
    assert len(result) == 23
    for raw, old in zip(result, nullcone_equations()):
        assert (raw['name'], raw['k']) == (old['name'], old['weight'])
        chart = as_t([(c, tuple(m[:-1])+(2*m[-1],)) for m, c in raw['terms']])
        assert chart == old['poly'], raw['name']
    for index, scale, equation in zip(SEVEN_INDICES, SEVEN_SCALES, seven_source_equations()):
        assert sp.expand(result[index]['expression']-scale*equation) == 0
    return result


def source_parameter_values(prime):
    result = []
    for index, parameter in enumerate(source_nullcone_parameters()):
        if index in SEVEN_INDICES:
            continue
        polynomial = {}
        for monomial, coefficient in parameter['terms']:
            assert int(coefficient.q) % prime
            polynomial[enc(monomial)] = int(coefficient.p)*pow(int(coefficient.q), -1, prime) % prime
        result.append({key: parameter[key] for key in ('name', 'k', 'd', 'e')} |
                      {'parameter_index': index, 'poly': polynomial})
    assert len(result) == 16
    return result


def old_module_representatives(generators, module):
    metadata = {}
    for g in generators['generators']:
        degrees = {sum(m[:6]) for c, m in g['terms']}
        assert len(degrees) == 1
        d = degrees.pop()
        parity = g['weight'] % 2
        metadata[g['name']] = (d, (g['weight']-4*d-3*parity)//6, parity)
    result = []
    for row in module['nullcone_module']['rows']:
        for word in row['representatives']:
            d = sum(metadata[name][0] for name in word)
            odd = sum(metadata[name][2] for name in word)
            assert odd % 2 == 0
            e = sum(metadata[name][1] for name in word)+odd//2
            assert 4*d+6*e == row['weight']
            result.append({'k': row['weight'], 'd': d, 'e': e, 'R_word': word})
    assert len(result) == module['nullcone_module']['module_generators_in_computed_range'] == 210
    return result


def parameter_product_cost(basis_rows, parameters, maximum):
    dimensions = {(row['d'], row['e']): row['rank'] for row in basis_rows}
    dimensions[0, 0] = 1
    blocks = []
    for row in basis_rows:
        if row['k'] > maximum:
            continue
        count = sum(dimensions.get((row['d']-f['d'], row['e']-f['e']), 0) for f in parameters)
        blocks.append({'d': row['d'], 'e': row['e'], 'k': row['k'],
                       'dimension': row['rank'], 'all_parameter_products': count})
    return blocks


def certify_pure_octic_quotient(generators, direct, e, complement_words):
    """Compute an exact QQ quotient block on the polynomial b8 slice.

    Set all a_i=0, b8=1, b7=0 and b4=-15*b6**2/56.  This kills all
    seven equations over QQ.  We do not assume this slice is faithful:
    the h7 actual basis words must have full rational rank on it.  All
    residual parameter products are included.  Rational functionals on
    polynomial coefficients annihilating every product certify positive
    quotient dimensions, in addition to the modular spanning upper bound.
    """
    from sympy.polys.rings import ring
    ring_QQ, *_ = ring('b0,b1,b2,b3,b5,b6', sp.QQ)

    def project(terms):
        out = {}
        for m, coefficient in terms:
            if any(m[:6]) or m[13]:
                continue
            n = (m[6], m[7], m[8], m[9], m[11], m[12]+2*m[10])
            c = sp.QQ.from_sympy(sp.Rational(coefficient)*(-sp.Rational(15, 56))**m[10])
            out[n] = out.get(n, sp.QQ.zero)+c
        return ring_QQ.from_dict(out)

    for equation in seven_source_equations():
        assert not project(sp.Poly(equation, *variables, domain=sp.QQ).terms())
    raw = {g['name']: project([(tuple(m), c) for c, m in g['terms']])
           for g in generators['generators']}
    candidates = []
    for word in direct['candidate_words']:
        value = ring_QQ.one
        for name in word:
            value *= raw[name]
        candidates.append(value)

    @lru_cache(None)
    def word_value(word):
        if not word:
            return ring_QQ.one
        return candidates[word[0]]*word_value(word[1:])

    rows = {(row['d'], row['e']): row for row in direct['rows']}
    target = rows[0, e]
    basis = [word_value(tuple(word)) for word in target['basis_words']]
    ideal, product_descriptors = [], []
    for i, parameter in enumerate(source_nullcone_parameters()):
        if i in SEVEN_INDICES or parameter['d'] or parameter['e'] > e:
            continue
        lower = e-parameter['e']
        words = [()] if lower == 0 else [tuple(w) for w in rows[0, lower]['basis_words']]
        value = project(parameter['terms'])
        for word in words:
            ideal.append(value*word_value(word))
            product_descriptors.append({'parameter_index': i, 'candidate_word': list(word)})
    complement = [word_value(tuple(word)) for word in complement_words]
    monomials = sorted(set().union(*(set(x) for x in basis+ideal+complement)))

    try:
        from flint import fmpq, fmpq_mat
        def scalar(c):
            return fmpq(int(c.numerator), int(c.denominator))
        def matrix(values):
            return fmpq_mat([[scalar(x.get(m, sp.QQ.zero)) for m in monomials] for x in values])
        def response_rank(values):
            return fmpq_mat(values).rank()
        backend = 'python-flint'
        basis_matrix, ideal_matrix, complement_matrix = map(matrix, (basis, ideal, complement))
        reduced, rank = ideal_matrix.rref()
        assert basis_matrix.rank() == target['rank'] == target['expected']
        rank = int(rank)
    except ImportError:
        def scalar(c):
            return sp.Rational(int(c.numerator), int(c.denominator))
        def matrix(values):
            return sp.Matrix([[scalar(x.get(m, sp.QQ.zero)) for m in monomials] for x in values])
        def response_rank(values):
            return sp.Matrix(values).rank()
        backend = 'sympy'
        basis_matrix, ideal_matrix, complement_matrix = map(matrix, (basis, ideal, complement))
        reduced, pivot_columns = ideal_matrix.rref()
        rank = len(pivot_columns)
        assert basis_matrix.rank() == target['rank'] == target['expected']
    dimension = len(basis)-rank
    assert dimension == len(complement)
    pivots = [next(j for j in range(len(monomials)) if reduced[i, j]) for i in range(rank)]
    functionals, responses = [], []
    for free in (j for j in range(len(monomials)) if j not in pivots):
        vector = [scalar(sp.QQ.zero) for _ in monomials]
        vector[free] = scalar(sp.QQ.one)
        for i, pivot in enumerate(pivots):
            vector[pivot] = -reduced[i, free]
        response = [sum(complement_matrix[i, j]*vector[j] for j in range(len(monomials)))
                    for i in range(len(complement))]
        if response_rank(responses+[response]) == len(responses):
            continue
        for i in range(len(ideal)):
            assert sum(ideal_matrix[i, j]*vector[j] for j in range(len(monomials))) == 0
        functionals.append([[list(m), str(c)] for m, c in zip(monomials, vector) if c])
        responses.append(response)
        if len(functionals) == dimension:
            break
    assert len(functionals) == dimension and response_rank(responses) == dimension
    return {'d': 0, 'e': e, 'k': 6*e, 'basis_dimension_QQ': len(basis),
            'slice_polynomial_coefficient_count': len(monomials),
            'all_parameter_products': product_descriptors, 'ideal_rank_QQ': rank,
            'quotient_dimension_QQ': dimension, 'arithmetic_backend': backend,
            'quotient_basis_words': complement_words,
            'coefficient_annihilators_QQ': functionals,
            'annihilator_values_on_complement': [[str(x) for x in row] for row in responses],
            'all_products_annihilated_exactly': True,
            'complement_response_rank_QQ': dimension}


def run(args):
    started = time.monotonic()
    assert sp.isprime(args.prime) and 2 < args.prime < 65536
    assert 0 <= args.max_weight <= 136 and 0 <= args.max_total <= 29
    generators, generators_hash = read_json(args.generators)
    module, module_hash = read_json(args.module)
    direct, direct_hash = read_json(args.basis)
    assert direct['field_prime'] == args.prime and direct['prefix'] == 7
    assert direct['input_files']['generators'] == generators_hash
    assert direct['input_files']['module'] == module_hash
    assert direct['max_weight'] >= args.max_weight and direct['max_total'] >= args.max_total
    rows = [row for row in direct['rows']
            if row['k'] <= args.max_weight and row['d']+row['e'] <= args.max_total]
    assert all(row['k'] == 4*row['d']+6*row['e'] for row in direct['rows'])
    points = sorted([(d, e) for d in range(args.max_total+1)
                     for e in range(args.max_total-d+1)
                     if 0 < 4*d+6*e <= args.max_weight],
                    key=lambda degree: (4*degree[0]+6*degree[1], degree))
    assert [(r['d'], r['e']) for r in rows] == points
    with tempfile.TemporaryDirectory(prefix='e14-parameter-input-') as folder:
        gpath, mpath = Path(folder)/'generators.json', Path(folder)/'module.json'
        gpath.write_text(json.dumps(generators))
        mpath.write_text(json.dumps(module))
        source, binding = source_generators(gpath, mpath, Quotient([], args.prime))
    assert len(source) == 153 and binding == direct['input_binding']
    assert direct['candidate_words'] == [g['word'] for g in source]
    assert direct['candidate_bidegrees'] == [[g['d'], g['e']] for g in source]
    parameters = source_parameter_values(args.prime)
    representatives = old_module_representatives(generators, module)
    known_dimensions = Counter((r['d'], r['e']) for r in representatives)

    # A smaller initial prefix suffices for the small pilot.  Its actual
    # basis minors are recomputed below, so no faithfulness is presumed.
    if args.max_weight <= 64:
        args.a5, args.b8, args.b7 = 64, 64, 1
        args.b7_b0_samples, args.extra_b8 = 1, 0
    else:
        args.a5, args.b8, args.b7 = 64, 64, 12
        args.b7_b0_samples, args.extra_b8 = 6, 80
    args.seed = 783212
    products = FiberProducts(source+parameters, args)
    assert len(products.infos) <= len(direct['fibers'])
    for current, saved in zip(products.infos, direct['fibers']):
        for key in ('chart', 'parameters', 'dimension', 'QQ_groebner_sha256'):
            assert current[key] == saved[key], (key, current['parameters'])
    from compute_even_quotient import quotient_hilbert
    hilbert = quotient_hilbert(7)
    basis_words = {(0, 0): [()]}
    basis_images = {(0, 0): products.unit.reshape(1, -1)}
    result = {
        'schema': 'e14-even-P23-module-spanning-v1', 'field_prime': args.prime,
        'max_weight': args.max_weight, 'max_total': args.max_total,
        'input_binding': binding,
        'input_files': {'generators': generators_hash, 'module': module_hash,
                        'even_direct': direct_hash},
        'candidate_words': direct['candidate_words'],
        'candidate_bidegrees': direct['candidate_bidegrees'],
        'parameters': [{key: f[key] for key in ('name', 'k', 'd', 'e', 'parameter_index')}
                       for f in parameters],
        'seven_parameter_QQ_identities': [
            {'seven_index': i, 'P23_index': j, 'scale': str(scale)}
            for i, (j, scale) in enumerate(zip(SEVEN_INDICES, SEVEN_SCALES))],
        'all_23_source_derivatives_and_T_chart_equalities_checked_QQ': True,
        'low_QQ_module_representatives': representatives,
        'low_QQ_module_count': 210,
        'target_components_including_unit': len(points)+1,
        'fibers': products.infos, 'source_coordinate_dimension': products.width,
        'matrix_product_backend': 'exact-binary64-blas' if args.exact_blas else 'integer',
        'quotient_dimension_policy': 'modular codimensions are QQ upper bounds; exact only for known low blocks or zero',
        'source_relation_coefficients_reconstructed_QQ': False,
        'rows': [],
    }
    for row in rows:
        block_start = time.monotonic()
        d, e, weight = row['d'], row['e'], row['k']
        expected = hilbert(d, e)
        assert row['rank'] == row['expected'] == expected
        words = [tuple(word) for word in row['basis_words']]
        images = proposed_word_images(words, d, e, source, basis_words, basis_images, products)
        assert images is not None and len(images) == expected
        pivots = row['minor_rows']
        assert len(pivots) == expected and all(0 <= i < products.width for i in pivots)
        projected_basis = images[:, pivots]
        basis_determinant, _ = determinant_mod(projected_basis, args.prime)
        assert basis_determinant and basis_determinant == row['minor_determinant_mod_p']
        basis_words[d, e], basis_images[d, e] = words, images
        echelon = DenseImageEchelon(expected, args.prime, args.exact_blas)
        selected_images, columns = [], []
        tested = 0
        for j, parameter in enumerate(parameters):
            if echelon.rank == expected:
                break
            lower = d-parameter['d'], e-parameter['e']
            if lower not in basis_images:
                continue
            lower_words = basis_words[lower]
            for begin in range(0, len(lower_words), args.batch_size):
                values = products.multiply(153+j, basis_images[lower][begin:begin+args.batch_size])[:, pivots]
                chosen = echelon.insert_batch(values)
                tested += len(values)
                for index in chosen:
                    selected_images.append(values[index])
                    columns.append({'parameter_index': parameter['parameter_index'],
                                    'candidate_word': list(lower_words[begin+index])})
                if echelon.rank == expected:
                    break
        ideal_rank = echelon.rank
        complement = []
        for begin in range(0, expected, args.batch_size):
            if echelon.rank == expected:
                break
            values = projected_basis[begin:begin+args.batch_size]
            chosen = echelon.insert_batch(values)
            for index in chosen:
                selected_images.append(values[index])
                complement.append(list(words[begin+index]))
        assert echelon.rank == expected and len(complement) == expected-ideal_rank
        minor = echelon.certify_minor(selected_images)
        minor['minor_source_rows'] = [pivots[i] for i in minor.pop('minor_rows')]
        upper = expected-ideal_rank
        known = known_dimensions[d, e] if weight <= 58 else (0 if upper == 0 else None)
        if weight <= 58:
            assert upper == known, ('low QQ quotient mismatch', d, e, upper, known)
        output = {'d': d, 'e': e, 'k': weight, 'dimension_A7': expected,
                  'A7_basis_minor_recomputed': True, 'ideal_rank_mod_p': ideal_rank,
                  'quotient_dimension_upper_bound_QQ': upper,
                  'quotient_dimension_QQ_if_known': known,
                  'parameter_products_tested': tested,
                  'all_parameter_products_exhausted': ideal_rank < expected,
                  'selected_ideal_columns': columns,
                  'quotient_spanning_words': complement, **minor,
                  'seconds': time.monotonic()-block_start}
        result['rows'].append(output)
        print({key: output[key] for key in ('d', 'e', 'k', 'dimension_A7',
               'ideal_rank_mod_p', 'quotient_dimension_upper_bound_QQ',
               'quotient_dimension_QQ_if_known', 'parameter_products_tested', 'seconds')}, flush=True)
        result['seconds'] = time.monotonic()-started
        write_certificate(args.output, result)
    result['pure_octic_QQ_certificates'] = []
    for weight in args.certify_pure_octic_weights:
        assert weight % 6 == 0 and 0 < weight <= args.max_weight
        row = next(r for r in result['rows'] if (r['d'], r['e']) == (0, weight//6))
        exact = certify_pure_octic_quotient(generators, direct, weight//6,
                                          row['quotient_spanning_words'])
        assert exact['quotient_dimension_QQ'] == row['quotient_dimension_upper_bound_QQ']
        row['quotient_dimension_QQ_if_known'] = exact['quotient_dimension_QQ']
        result['pure_octic_QQ_certificates'].append(exact)
        print({'exact_pure_octic_QQ_quotient': weight,
               'dimension': exact['quotient_dimension_QQ']}, flush=True)
    result['scope_complete'] = len(result['rows']) == len(points)
    result['all_saved_spanning_minors_nonzero'] = True
    result['quotient_dimension_sum_upper_bound_QQ_including_unit'] = 1+sum(
        r['quotient_dimension_upper_bound_QQ'] for r in result['rows'])
    high = [r for r in result['rows'] if r['k'] > 58 and r['quotient_dimension_upper_bound_QQ']]
    result['positive_high_modular_codimensions'] = [
        {key: row[key] for key in ('d', 'e', 'k', 'quotient_dimension_upper_bound_QQ')}
        for row in high]
    result['global_P23_spanning_proved'] = args.max_weight == 136 and args.max_total >= 29
    result['low_210_generate_globally_proved'] = result['global_P23_spanning_proved'] and not high
    result['quotient_dimension_sum_lower_bound_QQ_including_unit'] = 1+sum(
        r['quotient_dimension_QQ_if_known'] or 0 for r in result['rows'])
    result['all_scoped_quotient_dimensions_known_QQ'] = all(
        r['quotient_dimension_QQ_if_known'] is not None for r in result['rows'])
    result['global_P23_minimality_proved'] = (result['global_P23_spanning_proved'] and
                                            result['all_scoped_quotient_dimensions_known_QQ'])
    result['minimal_P23_generator_count_QQ_if_proved'] = (
        result['quotient_dimension_sum_upper_bound_QQ_including_unit']
        if result['global_P23_minimality_proved'] else None)
    result['max_spanning_representative_weight'] = max(
        (r['k'] for r in result['rows'] if r['quotient_dimension_upper_bound_QQ']), default=0)
    result['seconds'] = time.monotonic()-started
    write_certificate(args.output, result)
    print({key: result[key] for key in ('scope_complete',
           'quotient_dimension_sum_upper_bound_QQ_including_unit',
           'positive_high_modular_codimensions', 'global_P23_spanning_proved',
           'low_210_generate_globally_proved', 'seconds')}, flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--generators', required=True)
    parser.add_argument('--module', required=True)
    parser.add_argument('--basis', required=True)
    parser.add_argument('--output', required=True)
    parser.add_argument('--max-weight', type=int, default=64)
    parser.add_argument('--max-total', type=int, default=29)
    parser.add_argument('--prime', type=int, default=32003)
    parser.add_argument('--fiber-workers', type=int, default=3)
    parser.add_argument('--batch-size', type=int, default=64)
    parser.add_argument('--exact-blas', action='store_true')
    parser.add_argument('--certify-pure-octic-weights', type=int, nargs='*', default=[])
    run(parser.parse_args())
