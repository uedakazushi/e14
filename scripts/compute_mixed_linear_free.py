#!/usr/bin/env python3
"""Construct a T7-free basis of the quintic-linear even component A_1.

The 42 quintic-linear algebra generators times the certified H35 pure-octic
free basis generate A_1 over T7, in octic degrees <=21.  Source-coefficient
minors through that bound, together with the full rational Hilbert identity,
certify the displayed 210 free generators.  All source normalizations are
unchanged; residues of rational parameter coefficients use denominator
inverses modulo the declared prime.  No field evaluation or quotient of the
source polynomial ring is used to certify a relation.
"""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
import gzip
import hashlib
import json
from pathlib import Path
import resource
from time import monotonic

import numpy as np
from flint import fmpq, fmpq_mat, fmpq_mpoly_ctx, nmod_mat, nmod_mpoly_ctx

from compute_boundary_module import derivative
from compute_even_module import generator_table_binding
from odd_product_presentation import BatchedColumnBasis, chart_coordinates
from verify_parity_completion import even_bigraded_dimension


T7_DEGREES = (2, 3, 4, 5, 5, 6, 7)
FREE_COUNTS = (0, 1, 3, 6, 10, 15, 20, 24, 26, 26, 24, 20, 15, 10, 6, 3, 1)


def read(path):
    raw = path.read_bytes()
    if raw[:2] == b'\x1f\x8b':
        raw = gzip.decompress(raw)
    return json.loads(raw), hashlib.sha256(raw).hexdigest()


@lru_cache(None)
def parameter_monomials(degree, position=0):
    if degree < 0:
        return ()
    if position == 7:
        return ((),) if degree == 0 else ()
    d = T7_DEGREES[position]
    return tuple((a,)+tail for a in range(degree//d+1)
                 for tail in parameter_monomials(degree-a*d, position+1))


def run(args):
    start = monotonic()
    data, gh = read(args.generators)
    module, mh = read(args.module)
    pure, ph = read(args.pure_octic)
    p = args.prime
    binding = generator_table_binding(data['generators'])
    assert binding == module['generator_table_binding'] == pure['input_binding']
    assert pure['complete'] and pure['seven_parameter_hsop']['explicit_free_basis_constructed']
    context = nmod_mpoly_ctx.get(tuple('a'+str(i) for i in range(6))
                                 + tuple('b'+str(i) for i in range(7)), p, 'lex')
    values, metadata = {}, {}
    for g in data['generators']:
        differential = defaultdict(int)
        chart = defaultdict(int)
        ds = set()
        for coefficient, monomial in g['terms']:
            m = tuple(monomial)
            assert type(coefficient) is int and len(m) == 15
            assert sum(x*y for x, y in zip(m, (4,)*6+(6,)*8+(3,))) == g['weight']
            assert sum(x*y for x, y in zip(m, tuple(range(-4, 2))+tuple(range(-6, 2))+(1,))) == 0
            ds.add(sum(m[:6]))
            for target, factor in derivative(m).items():
                differential[target] += coefficient*factor
            if m[13] == 0:
                chart[m[:13]] += coefficient
        assert not any(differential.values()) and len(ds) == 1
        d = ds.pop()
        metadata[g['name']] = (d, g['weight'])
        values[g['name']] = context.from_dict({m: c % p for m, c in chart.items() if c % p})

    def word_value(word):
        ans = context.constant(1)
        for name in word:
            ans *= values[name]
        return ans

    words = [w for row in module['algebra_indecomposable_rows'] for w in row['representatives']]
    assert len(words) == 153
    mixed = []
    for index, word in enumerate(words):
        d = sum(metadata[n][0] for n in word)
        weight = sum(metadata[n][1] for n in word)
        if d == 1:
            assert (weight-4) % 6 == 0
            mixed.append({'even_global_index': index, 'e': (weight-4)//6,
                          'word': word, 'value': word_value(word)})
    assert len(mixed) == 42 and max(g['e'] for g in mixed) == 8
    mixed_lookup = {r['even_global_index']: r for r in mixed}

    parameters = []
    for parameter in pure['parameters']:
        chart = defaultdict(int)
        for text, monomial in parameter['source_terms']:
            scalar = Fraction(text)
            assert scalar.denominator % p
            if monomial[7] == 0:
                m = (0,)*6+tuple(monomial[:7])
                chart[m] += scalar.numerator*pow(scalar.denominator, -1, p)
        parameters.append(context.from_dict({m: c % p for m, c in chart.items() if c % p}))
    t7 = parameters[:6]+[parameters[6]-parameters[7]]
    h35 = [(r['e'], word_value(r['R_word'])) for r in pure['representatives']]
    assert len(h35) == 28
    h35 += [(pure['representatives'][j]['e']+7,
             parameters[7]*word_value(pure['representatives'][j]['R_word'])) for j in range(7)]
    assert len(h35) == 35 and max(e for e, _ in h35) == 13
    candidates = defaultdict(list)
    for h_index, (h_degree, h_value) in enumerate(h35):
        for g in mixed:
            candidates[h_degree+g['e']].append({
                'even_global_index': g['even_global_index'], 'h35_index': h_index,
                'e': h_degree+g['e'], 'weight': 4+6*(h_degree+g['e'])})
    assert sum(map(len, candidates.values())) == 1470 and max(candidates) == 21

    def basis_value(record):
        return mixed_lookup[record['even_global_index']]['value']*h35[record['h35_index']][1]

    rational_context = fmpq_mpoly_ctx.get(tuple('a'+str(i) for i in range(6))
                                         + tuple('b'+str(i) for i in range(7)), 'lex')
    raw_generators = {g['name']: g for g in data['generators']}

    @lru_cache(None)
    def rational_word(word):
        if not word:
            return rational_context.constant(1)
        g = raw_generators[word[0]]
        chart = defaultdict(int)
        for c, m in g['terms']:
            if m[13] == 0:
                chart[tuple(m[:13])] += c
        return rational_context.from_dict(dict(chart))*rational_word(word[1:])

    rational_parameters = []
    for parameter in pure['parameters']:
        terms = {}
        for text, m in parameter['source_terms']:
            if m[7] == 0:
                c = Fraction(text)
                terms[(0,)*6+tuple(m[:7])] = fmpq(c.numerator, c.denominator)
        rational_parameters.append(rational_context.from_dict(terms))
    rational_t7 = rational_parameters[:6]+[rational_parameters[6]-rational_parameters[7]]

    @lru_cache(None)
    def rational_h35(index):
        if index < 28:
            return rational_word(tuple(pure['representatives'][index]['R_word']))
        return rational_parameters[7]*rational_word(tuple(pure['representatives'][index-28]['R_word']))

    @lru_cache(None)
    def rational_parameter_value(powers):
        if not any(powers):
            return rational_context.constant(1)
        i = next(i for i, a in enumerate(powers) if a)
        lower = tuple(a-int(i == j) for j, a in enumerate(powers))
        return rational_t7[i]*rational_parameter_value(lower)

    @lru_cache(maxsize=4096)
    def parameter_value(exponents):
        if not any(exponents):
            return context.constant(1)
        i = next(i for i, a in enumerate(exponents) if a)
        lower = tuple(a-int(i == j) for j, a in enumerate(exponents))
        return t7[i]*parameter_value(lower)

    result = {'schema': 'e14-mixed-linear-T7-free-v1',
              'input_files': {'generators': gh, 'module': mh, 'pure_octic': ph},
              'input_binding': binding, 'prime': p, 'd': 1,
              'parameter_degrees': list(T7_DEGREES),
              'parameter_names': pure['parameter_variables'][:6]+['K_7_11-K_7_12'],
              'normalization': 'original source parameters and original source generator words',
              'even_global_indices': [g['even_global_index'] for g in mixed],
              'source_coordinate_order': [*('a'+str(i) for i in range(6)), *('b'+str(i) for i in range(7))],
              'chart': 'b7=0,c=1; all input words are source D-invariants of the declared bidegree',
              'free_shift_counts': list(FREE_COUNTS),
              'complete_generation_bound_e': 21, 'complete_generation_bound_weight': 130,
              'generation_bound_input': '42 A_g-module generators times the certified T7-basis H35; maximal e is 8+13',
              'basis': [], 'rows': [], 'complete': False}
    prior_seconds, prior_peak = 0.0, 0.0
    if args.resume:
        previous, _ = read(args.resume)
        assert previous['schema'] == result['schema'] and previous['input_files'] == result['input_files']
        assert previous['prime'] == p
        result['basis'], result['rows'] = previous['basis'], previous['rows']
        prior_seconds = previous.get('seconds', 0.0)
        prior_peak = previous.get('summary', {}).get('peak_rss_mib', 0.0)
    basis = [basis_value(r) for r in result['basis']]

    @lru_cache(None)
    def rational_basis_value(index):
        r = result['basis'][index]
        return rational_word(tuple(words[r['even_global_index']]))*rational_h35(r['h35_index'])

    def save():
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(result, separators=(',', ':'))+'\n')

    for e in range(len(result['rows'])+1, args.max_degree+1):
        block_start = monotonic()
        coords = chart_coordinates(1, e)
        lookup = {m: j for j, m in enumerate(coords)}
        expected = even_bigraded_dimension(1, e)
        extra = FREE_COUNTS[e] if e < len(FREE_COUNTS) else 0
        labels = [(i, exponents) for i, r in enumerate(result['basis'])
                  for exponents in parameter_monomials(e-r['e'])]
        assert len(labels) == expected-extra
        selection = BatchedColumnBasis(len(coords), p, args.exact_blas)
        print({'phase': 'basis', 'e': e, 'dimension': expected,
               'coordinates': len(coords), 'lower_columns': len(labels), 'new_basis_expected': extra}, flush=True)

        def coefficient_rows(pairs):
            rows = np.zeros((len(pairs), len(coords)), dtype=np.int64)
            for j, (i, exponents) in enumerate(pairs):
                for monomial, scalar in (basis[i]*parameter_value(exponents)).to_dict().items():
                    rows[j, lookup[monomial]] = int(scalar)
            return rows

        for offset in range(0, len(labels), args.batch_size):
            batch = labels[offset:offset+args.batch_size]
            chosen = selection.insert(coefficient_rows(batch))
            assert len(chosen) == len(batch), ('old free words lost rank', e, offset)
        new_indices = []
        for offset in range(0, len(candidates[e]), args.batch_size):
            if len(new_indices) == extra:
                break
            batch = candidates[e][offset:offset+args.batch_size]
            images = np.zeros((len(batch), len(coords)), dtype=np.int64)
            for j, r in enumerate(batch):
                for monomial, scalar in basis_value(r).to_dict().items():
                    images[j, lookup[monomial]] = int(scalar)
            chosen = selection.insert(images)
            for j in chosen:
                index = len(result['basis'])
                result['basis'].append(batch[j])
                basis.append(basis_value(batch[j]))
                labels.append((index, (0,)*7))
                new_indices.append(index)
        assert len(new_indices) == extra and selection.rank == expected
        selected = [coords[j] for j in selection.pivots]
        # The determinant is computed from the untransformed source columns.
        del selection
        positions = {m: i for i, m in enumerate(selected)}
        minor = nmod_mat(expected, expected, p)
        for j, (i, exponents) in enumerate(labels):
            for monomial, scalar in (basis[i]*parameter_value(exponents)).to_dict().items():
                row = positions.get(monomial)
                if row is not None:
                    minor[row, j] = int(scalar)
        determinant = int(minor.det())
        assert determinant
        del minor
        result['rows'].append({'e': e, 'weight': 4+6*e, 'dimension': expected,
                               'columns': [[i, list(powers)] for i, powers in labels],
                               'source_rows': [list(m) for m in selected],
                               'determinant_mod_prime': determinant,
                               'new_basis_indices': new_indices,
                               'seconds': round(monotonic()-block_start, 3)})
        result['seconds'] = round(prior_seconds+monotonic()-start, 3)
        save()
        print({'e': e, 'rank': expected, 'basis_so_far': len(basis),
               'determinant': determinant, 'seconds': result['rows'][-1]['seconds']}, flush=True)
    result['complete'] = args.max_degree == 21
    if result['complete']:
        assert len(basis) == 210
        assert Counter(r['e'] for r in result['basis']) == Counter({e: n for e, n in enumerate(FREE_COUNTS) if n})
        result['summary'] = {'free_rank': 210, 'max_basis_e': 16, 'max_basis_weight': 100,
                             'checked_component_dimensions_sum': sum(r['dimension'] for r in result['rows']),
                             'seconds': round(prior_seconds+monotonic()-start, 3),
                             'peak_rss_mib': round(max(prior_peak, resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024), 1)}
        action_rows, eliminated = [], set()
        for e in range(8, 17):
            block_start = monotonic()
            row = result['rows'][e-1]
            labels = [(i, tuple(powers)) for i, powers in row['columns']]
            positions = {tuple(m): i for i, m in enumerate(row['source_rows'])}
            low = [i for i, b in enumerate(result['basis']) if b['e'] == e-7]
            high = [i for i, b in enumerate(result['basis']) if b['e'] == e]
            size = row['dimension']
            matrix, rhs = nmod_mat(size, size, p), nmod_mat(size, len(low), p)
            for j, (i, powers) in enumerate(labels):
                for m, c in (basis[i]*parameter_value(powers)).to_dict().items():
                    k = positions.get(m)
                    if k is not None:
                        matrix[k, j] = int(c)
            for j, i in enumerate(low):
                for m, c in (parameters[7]*basis[i]).to_dict().items():
                    k = positions.get(m)
                    if k is not None:
                        rhs[k, j] = int(c)
            solved = matrix.solve(rhs)
            assert matrix*solved == rhs
            unit_columns = {i: j for j, (i, powers) in enumerate(labels) if not any(powers)}
            action = nmod_mat([[int(solved[unit_columns[i], j]) for j in range(len(low))]
                              for i in high], p)
            reduced, rank = action.transpose().rref()
            pivots = [next(j for j in range(len(high)) if reduced[i, j]) for i in range(rank)]
            rational_action = None
            if rank < min(len(low), len(high)):
                # A modular rank deficit gives no characteristic-zero upper
                # bound.  In these degrees solve the original source minor
                # over QQ and determine the small quotient rank exactly.
                exact, target = fmpq_mat(size, size), fmpq_mat(size, len(low))
                for j, (i, powers) in enumerate(labels):
                    for m, c in (rational_basis_value(i)*rational_parameter_value(powers)).to_dict().items():
                        k = positions.get(m)
                        if k is not None:
                            exact[k, j] = c
                for j, i in enumerate(low):
                    for m, c in (rational_parameters[7]*rational_basis_value(i)).to_dict().items():
                        k = positions.get(m)
                        if k is not None:
                            target[k, j] = c
                solution = exact.solve(target, algorithm='dixon')
                assert exact*solution == target
                qaction = fmpq_mat([[solution[unit_columns[i], j] for j in range(len(low))]
                                   for i in high])
                qreduced, qrank = qaction.transpose().rref()
                assert qrank == rank
                pivots = [next(j for j in range(len(high)) if qreduced[i, j]) for i in range(rank)]
                rational_action = [[str(qaction[i, j]) for j in range(len(low))] for i in range(len(high))]
            removed = [high[j] for j in pivots]
            eliminated.update(removed)
            action_rows.append({'e': e, 'source_basis_indices': low, 'target_basis_indices': high,
                                'coordinate_matrix_mod_prime': [[int(x) for x in line] for line in action.tolist()], 'rank': rank,
                                'maximal_rank': rank == min(len(low), len(high)),
                                'rational_coordinate_matrix': rational_action,
                                'eliminated_basis_indices': removed,
                                'seconds': round(monotonic()-block_start, 3)})
            print({'phase': 'P8_quotient', 'e': e, 'rank': rank,
                   'QQ_rank_computed': rational_action is not None,
                   'seconds': action_rows[-1]['seconds']}, flush=True)
        selected = [i for i in range(210) if i not in eliminated]
        beta0 = Counter(result['basis'][i]['e'] for i in selected)
        beta1 = {e: beta0[e]-(FREE_COUNTS[e] if e < len(FREE_COUNTS) else 0)
                 +(FREE_COUNTS[e-7] if 0 <= e-7 < len(FREE_COUNTS) else 0)
                 for e in range(24)}
        beta1 = {e: n for e, n in beta1.items() if n}
        assert len(selected) == sum(beta1.values()) == 162
        assert all(n > 0 for n in beta1.values()) and max(beta0) == 13 and max(beta1) == 23
        result['P8_minimal_module'] = {
            'generator_count': 162, 'relation_count': 162,
            'generator_basis_indices': selected,
            'beta0_coefficient_degrees': dict(sorted(beta0.items())),
            'beta1_coefficient_degrees': beta1, 't0_weight': 82, 't1_weight': 142,
            'S21_relation_weight_bound': 142, 'Ag_relation_weight_bound': 130,
            'quotient_multiplication': action_rows,
            'relation_matrix_coefficients_constructed': False,
            'proof_input': 'T7-free210 implies depth7 over P8 and projective dimension1; exact z-ranks identify minimal generators, then full Hilbert identity determines all first Betti shifts'}
    result['seconds'] = round(prior_seconds+monotonic()-start, 3)
    save()
    print({'complete': result['complete'], 'basis': len(basis), 'seconds': result['seconds']}, flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--generators', type=Path, required=True)
    parser.add_argument('--module', type=Path, required=True)
    parser.add_argument('--pure-octic', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--resume', type=Path)
    parser.add_argument('--max-degree', type=int, default=21)
    parser.add_argument('--prime', type=int, default=32003)
    parser.add_argument('--batch-size', type=int, default=128)
    parser.add_argument('--exact-blas', action='store_true')
    args = parser.parse_args()
    assert 1 <= args.max_degree <= 21 and args.prime == 32003 and args.batch_size > 0
    run(args)
