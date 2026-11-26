#!/usr/bin/env python3
"""Extend an exact bounded presentation with supplied D-invariant generators.

The source certificate is made by compute_invariants.py (or this script).
The extension is made by compute_even_module.py with both kernel options.
All polynomial arithmetic and ranks are over QQ.  T-chart spanning is
compared with the full Hilbert formula, and relation kernels are computed
in quintic-degree blocks.  The output remains a bounded certificate; it
does not prove generation or relations beyond the specified weight.
"""

import argparse
import hashlib
import json
from collections import defaultdict
from functools import lru_cache
from math import gcd, lcm
from pathlib import Path

from sympy import Matrix
from sympy.polys.matrices import DomainMatrix

from compute_boundary_module import W, ZERO, as_t, derivative, hilbert, mul


def normalize(vector):
    denominator = lcm(*(int(x.q) for x in vector))
    result = [int(x*denominator) for x in vector]
    divisor = gcd(*result)
    assert divisor
    result = [x//divisor for x in result]
    if next(x for x in result if x) < 0:
        result = [-x for x in result]
    return result


def exact_rref(columns, monomials=None):
    if monomials is None:
        monomials = sorted(set(m for column in columns for m in column))
    matrix = Matrix(len(monomials), len(columns),
                    lambda i, j: columns[j].get(monomials[i], 0))
    reduced, pivots = DomainMatrix.from_Matrix(matrix).to_field().rref(method='GJ')
    return reduced.to_Matrix(), tuple(pivots)


def calculate(source_path, extension_path, maximum, first_syzygies=False):
    data = json.loads(source_path.read_text())
    extension = json.loads(extension_path.read_text())
    available = max(row['weight'] for row in data['dimensions'])
    assert [r['weight'] for r in data['dimensions']] == list(range(1, available+1))
    assert available < maximum <= extension['maximum_weight']
    assert extension.get('input_maximum_weight', available) <= available
    if 'generators' in extension:
        extra = extension['generators']
    else:
        extra = extension['additional_odd_generators'] + extension['additional_even_generators']
    extra = sorted((g for g in extra if available < g['weight'] <= maximum),
                   key=lambda g: (g['weight'], int(g['name'].split('_')[-1])))
    generators = data['generators'] + extra
    indices = {g['name']: j for j, g in enumerate(generators)}
    assert len(indices) == len(generators)
    weights = [g['weight'] for g in generators]
    degrees, polynomials = [], []
    source_weights = [4]*6 + [6]*8 + [3]
    source_ell = [i-4 for i in range(6)] + [j-6 for j in range(8)] + [1]
    for generator in generators:
        dp = defaultdict(int)
        quintic_degrees = set()
        for coefficient, monomial in generator['terms']:
            assert isinstance(coefficient, int) and coefficient
            assert len(monomial) == 15 and all(isinstance(e, int) and e >= 0 for e in monomial)
            assert sum(e*w for e, w in zip(monomial, source_weights)) == generator['weight']
            assert sum(e*w for e, w in zip(monomial, source_ell)) == 0
            quintic_degrees.add(sum(monomial[:6]))
            for mon, value in derivative(monomial).items():
                dp[mon] += coefficient*value
        assert len(quintic_degrees) == 1 and not any(dp.values())
        degrees.append(quintic_degrees.pop())
        polynomial = as_t(generator['terms'])
        assert polynomial and all(sum(e*w for e, w in zip(mon, W)) == generator['weight']
                                  for mon in polynomial)
        polynomials.append(polynomial)

    @lru_cache(None)
    def generator_monomials(weight, start=0):
        if weight == 0:
            return ((),)
        return tuple((j,)+tail for j in range(start, len(generators)) if weights[j] <= weight
                     for tail in generator_monomials(weight-weights[j], j))

    @lru_cache(None)
    def evaluate(monomial):
        if not monomial:
            return {ZERO: 1}
        return mul(polynomials[monomial[0]], evaluate(monomial[1:]))

    def degree(monomial):
        return sum(degrees[j] for j in monomial)

    def relation_polynomial(record):
        result = defaultdict(int)
        for coefficient, names in record['terms']:
            result[tuple(sorted(indices[name] for name in names))] += coefficient
        result = {mon: c for mon, c in result.items() if c}
        assert result and all(sum(weights[j] for j in mon) == record['weight'] for mon in result)
        assert len({degree(mon) for mon in result}) == 1
        return result

    relations = defaultdict(list)
    for record in data['relations']:
        relations[record['weight']].append(relation_polynomial(record))
    hilbert_dimensions = hilbert(maximum)

    # Validate each old full relation space needed for P_+ I in the extension.
    required = sorted({k-w for k in range(available+1, maximum+1) for w in weights
                       if 0 < k-w <= available})
    if first_syzygies:
        # A nonconstant syzygy coefficient has weight at least min(weights).
        # No larger relation can occur in the requested homogeneous kernels.
        required = list(range(1, min(available, maximum-min(weights))+1))
    old_minimal = defaultdict(list)
    for record in data['minimal_relations']:
        old_minimal[record['weight']].append(relation_polynomial(record))
    for weight in required:
        monomials = generator_monomials(weight)
        old = relations[weight]
        _, spanning_pivots = exact_rref([evaluate(mon) for mon in monomials])
        assert len(spanning_pivots) == hilbert_dimensions[weight], ('input spanning', weight)
        for relation in old:
            value = defaultdict(int)
            for mon, coefficient in relation.items():
                for exponent, a in evaluate(mon).items():
                    value[exponent] += coefficient*a
            assert not any(value.values()), ('input relation identity', weight)
        _, pivots = exact_rref(old, monomials)
        assert len(pivots) == len(old) == len(monomials)-hilbert_dimensions[weight]
        if first_syzygies:
            lower = [{tuple(sorted(mon+(j,))): c for mon, c in relation.items()}
                     for j, w in enumerate(weights) for relation in relations[weight-w]]
            _, lower_pivots = exact_rref(lower, monomials)
            _, contained = exact_rref(old+old_minimal[weight], monomials)
            _, spanning = exact_rref(lower+old_minimal[weight], monomials)
            assert len(contained) == len(spanning) == len(old)
            assert len(old_minimal[weight]) == len(old)-len(lower_pivots)
    print({'phase': 'input', 'source_membership': True,
           'lower_relation_weights_verified': required}, flush=True)

    rows = []
    for weight in range(available+1, maximum+1):
        monomials = generator_monomials(weight)
        blocks = defaultdict(list)
        for monomial in monomials:
            blocks[degree(monomial)].append(monomial)
        new_relations, rank = [], 0
        for quintic_degree, block in sorted(blocks.items()):
            columns = [evaluate(mon) for mon in block]
            reduced, pivots = exact_rref(columns)
            rank += len(pivots)
            pivot_set = set(pivots)
            for free in range(len(block)):
                if free in pivot_set:
                    continue
                vector = [0]*len(block)
                vector[free] = 1
                for row, pivot in enumerate(pivots):
                    vector[pivot] = -reduced[row, free]
                # sympify the entries through Matrix, including the free integer.
                vector = normalize(Matrix(vector))
                relation = {mon: coefficient for mon, coefficient in zip(block, vector) if coefficient}
                value = defaultdict(int)
                for mon, coefficient in relation.items():
                    for exponent, a in evaluate(mon).items():
                        value[exponent] += coefficient*a
                assert not any(value.values()), ('new relation identity', weight, quintic_degree)
                new_relations.append(relation)
        assert rank == hilbert_dimensions[weight], ('full spanning', weight, rank)
        assert len(new_relations) == len(monomials)-rank

        lower = []
        for j, w in enumerate(weights):
            for relation in relations[weight-w]:
                lower.append({tuple(sorted(mon+(j,))): coefficient
                              for mon, coefficient in relation.items()})
        selected, lower_rank = [], 0
        for quintic_degree in sorted(blocks):
            lo = [p for p in lower if degree(next(iter(p))) == quintic_degree]
            full = [p for p in new_relations if degree(next(iter(p))) == quintic_degree]
            _, pivots = exact_rref(lo+full, blocks[quintic_degree])
            assert len(pivots) == len(full), ('lower relations outside kernel', weight)
            lower_rank += sum(j < len(lo) for j in pivots)
            selected.extend(full[j-len(lo)] for j in pivots if j >= len(lo))
        assert len(selected) == len(new_relations)-lower_rank

        def serialize(relation):
            return {'weight': weight,
                    'terms': [(coefficient, [generators[j]['name'] for j in mon])
                              for mon, coefficient in sorted(relation.items())]}

        data['relations'].extend(serialize(r) for r in new_relations)
        data['minimal_relations'].extend(serialize(r) for r in selected)
        relations[weight] = new_relations
        row = {'weight': weight, 'dimension': rank,
               'new_generators': sum(g['weight'] == weight for g in extra),
               'relations': len(new_relations), 'minimal_relations': len(selected)}
        data['dimensions'].append(row)
        details = dict(row, polynomial_ring_dimension=len(monomials),
                       lower_relation_rank=lower_rank, lower_relation_columns=len(lower))
        rows.append(details)
        print(details, flush=True)
    data['generators'] = generators
    data['extension_verification'] = {
        'field': 'QQ', 'source_weight_bound': available, 'weight_bound': maximum,
        'source_sha256': hashlib.sha256(source_path.read_bytes()).hexdigest(),
        'extension_sha256': hashlib.sha256(extension_path.read_bytes()).hexdigest(),
        'source_relation_weights_reverified': required,
        'source_membership_verified': True, 'T_spanning_hilbert_verified': True,
        'full_relation_kernels_verified': True, 'minimal_relation_quotients_verified': True,
        'rows': rows}
    if first_syzygies:
        minimal = [relation_polynomial(r) for r in data['minimal_relations']]
        relation_weights = [r['weight'] for r in data['minimal_relations']]
        syzygy_rows, syzygy_basis = [], []
        for weight in range(1, maximum+1):
            columns, labels = [], []
            for index, (relation, rw) in enumerate(zip(minimal, relation_weights)):
                # Constant coefficients cannot occur: the chosen relations
                # are independent modulo the ideal generated in lower weights.
                if rw >= weight:
                    continue
                for monomial in generator_monomials(weight-rw):
                    labels.append((index, monomial))
                    columns.append({tuple(sorted(mon+monomial)): c
                                    for mon, c in relation.items()})
            reduced, pivots = exact_rref(columns)
            free_columns = sorted(set(range(len(columns)))-set(pivots))
            for free in free_columns:
                vector = [0]*len(columns)
                vector[free] = 1
                for row, pivot in enumerate(pivots):
                    vector[pivot] = -reduced[row, free]
                vector = normalize(Matrix(vector))
                value = defaultdict(int)
                for coefficient, column in zip(vector, columns):
                    if coefficient:
                        for monomial, a in column.items():
                            value[monomial] += coefficient*a
                assert not any(value.values()), ('first syzygy identity', weight)
                syzygy_basis.append({
                    'weight': weight,
                    'terms': [(coefficient, labels[j][0],
                               [generators[a]['name'] for a in labels[j][1]])
                              for j, coefficient in enumerate(vector) if coefficient]})
            syzygy_rows.append({'weight': weight, 'coefficient_columns': len(columns),
                               'rank': len(pivots), 'dimension': len(free_columns)})
            if free_columns:
                print({'phase': 'first_syzygies', **syzygy_rows[-1]}, flush=True)
        data['first_syzygy_spaces'] = {
            'field': 'QQ', 'weight_bound': maximum,
            'relation_indexing': 'zero-based index in minimal_relations',
            'rows': syzygy_rows, 'basis': syzygy_basis,
            'first_nonzero_weight': next((r['weight'] for r in syzygy_rows if r['dimension']), None)}
    return data


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--invariants', type=Path, required=True)
    parser.add_argument('--generator-extension', type=Path, required=True)
    parser.add_argument('--max-weight', type=int, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--first-syzygies', action='store_true',
                        help='Also compute all homogeneous first-syzygy spaces through the bound.')
    args = parser.parse_args()
    result = calculate(args.invariants, args.generator_extension, args.max_weight,
                       args.first_syzygies)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2)+'\n')
    print({'weight_bound': args.max_weight, 'generators': len(result['generators']),
           'full_relation_basis_size': len(result['relations']),
           'minimal_relations': len(result['minimal_relations'])}, flush=True)
