#!/usr/bin/env python3
"""Extend an exact bounded presentation with supplied D-invariant generators.

The source certificate is made by compute_invariants.py (or this script).
The extension is made by compute_even_module.py with both kernel options.
All polynomial arithmetic and ranks are over QQ.  T-chart spanning is
compared with the full Hilbert formula, and relation kernels are computed
in quintic-degree blocks.  The output remains a bounded certificate; it
does not prove generation or relations beyond the specified weight.
With --first-syzygies, both the full kernels Z_k and the indecomposable
quotients (Z/P_+ Z)_k are computed.  Their bases and verification scopes
are reported separately; a saved input syzygy basis is not silently reused.
"""

import argparse
import hashlib
import json
from collections import defaultdict
from functools import lru_cache
from math import gcd, lcm
from pathlib import Path
from time import monotonic

from sympy import QQ
from sympy.polys.matrices import DomainMatrix

from compute_boundary_module import W, ZERO, as_t, derivative, hilbert, mul
from compute_even_module import KernelCoordinates


def normalize(vector):
    """Primitive integral normalization of a sparse rational vector."""
    denominator = lcm(*(int(x.denominator) for x in vector.values()))
    result = {j: int(x*denominator) for j, x in vector.items() if x}
    divisor = gcd(*result.values())
    assert divisor
    sign = 1 if result[min(result)] > 0 else -1
    return {j: sign*x//divisor for j, x in result.items()}


def exact_rref(columns, monomials=None):
    if monomials is None:
        monomials = sorted(set(m for column in columns for m in column))
    positions = {mon: i for i, mon in enumerate(monomials)}
    entries = defaultdict(dict)
    for j, column in enumerate(columns):
        for mon, coefficient in column.items():
            if coefficient and mon in positions:
                entries[positions[mon]][j] = QQ.convert(coefficient)
    matrix = DomainMatrix(dict(entries), (len(monomials), len(columns)), QQ)
    reduced, pivots = matrix.rref(method='GJ')
    return reduced.to_dod(), tuple(pivots)


def nullspace_vectors(reduced, pivots, column_count):
    """Return (free column, primitive vector) from a QQ RREF."""
    free = sorted(set(range(column_count))-set(pivots))
    vectors = {j: {j: QQ.one} for j in free}
    for row, pivot in enumerate(pivots):
        for j, coefficient in reduced.get(row, {}).items():
            if j in vectors and coefficient:
                vectors[j][pivot] = -coefficient
    return [(j, normalize(vectors[j])) for j in free]


def generator_table(generators):
    """Bind generator names to their exact source coefficients, not metadata."""
    table = []
    for generator in generators:
        terms = defaultdict(int)
        for coefficient, exponent in generator['terms']:
            terms[tuple(exponent)] += coefficient
        table.append([generator['name'], generator['weight'],
                      [[list(m), c] for m, c in sorted(terms.items()) if c]])
    return table


def table_digest(table):
    return hashlib.sha256(json.dumps(table, separators=(',', ':')).encode()).hexdigest()


def calculate(source_path, extension_path, maximum, first_syzygies=False):
    data = json.loads(source_path.read_text())
    if first_syzygies:
        # This basis is rebuilt below, including every old weight.  Releasing
        # the unused input avoids retaining two large syzygy certificates.
        data.pop('first_syzygy_spaces', None)
    extension = json.loads(extension_path.read_text())
    available = max(row['weight'] for row in data['dimensions'])
    assert [r['weight'] for r in data['dimensions']] == list(range(1, available+1))
    assert available < maximum <= extension['maximum_weight']
    assert extension.get('input_maximum_weight', available) <= available
    if 'generators' in extension:
        extra = extension['generators']
        inherited = [g for g in extra if g['weight'] <= available]
        if inherited:
            assert sorted(generator_table(inherited)) == sorted(generator_table(data['generators'])), \
                'extension generator names or source coefficients differ from the input basis'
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
        started = monotonic()
        monomials = generator_monomials(weight)
        blocks = defaultdict(list)
        for monomial in monomials:
            blocks[degree(monomial)].append(monomial)
        # Membership was checked above.  The free-coefficient lemma gives
        # faithful coordinates on each D-kernel, with no modular estimates.
        coordinates = KernelCoordinates(weight)
        new_relations, rank = [], 0
        for quintic_degree, block in sorted(blocks.items()):
            columns = [evaluate(mon) for mon in block]
            reduced, pivots = exact_rref(columns, coordinates.blocks[quintic_degree]['rows'])
            rank += len(pivots)
            for _, vector in nullspace_vectors(reduced, pivots, len(block)):
                relation = {block[j]: coefficient for j, coefficient in vector.items()}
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
                       lower_relation_rank=lower_rank, lower_relation_columns=len(lower),
                       seconds=round(monotonic()-started, 3))
        rows.append(details)
        print(details, flush=True)
    data['generators'] = generators
    data['extension_verification'] = {
        'field': 'QQ', 'source_weight_bound': available, 'weight_bound': maximum,
        'source_sha256': hashlib.sha256(source_path.read_bytes()).hexdigest(),
        'extension_sha256': hashlib.sha256(extension_path.read_bytes()).hexdigest(),
        'source_relation_weights_reverified': required,
        'source_membership_verified': True, 'T_spanning_hilbert_verified': True,
        'relation_kernel_coordinates': 'faithful source-D free coefficients in the T chart',
        'full_relation_kernels_verified': True, 'minimal_relation_quotients_verified': True,
        'rows': rows}
    if first_syzygies:
        minimal = [relation_polynomial(r) for r in data['minimal_relations']]
        relation_weights = [r['weight'] for r in data['minimal_relations']]
        syzygy_rows, syzygy_basis, minimal_basis_indices = [], [], []
        full_by_weight = defaultdict(list)
        # A later lower product has weight at least this basis weight plus
        # min(weights).  Higher bases remain in the output but need not be
        # retained a second time in the multiplier cache.
        last_multiplier_weight = maximum-min(weights)
        for weight in range(1, maximum+1):
            started = monotonic()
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
            kernel = nullspace_vectors(reduced, pivots, len(columns))
            del reduced  # the integral kernel now contains all needed data
            first_basis_index = len(syzygy_basis)
            for _, vector in kernel:
                value = defaultdict(int)
                for j, coefficient in vector.items():
                    for monomial, a in columns[j].items():
                        value[monomial] += coefficient*a
                assert not any(value.values()), ('first syzygy identity', weight)
                if weight <= last_multiplier_weight:
                    full_by_weight[weight].append({labels[j]: c for j, c in vector.items()})
                syzygy_basis.append({
                    'weight': weight,
                    'terms': [(coefficient, labels[j][0],
                               [generators[a]['name'] for a in labels[j][1]])
                              for j, coefficient in sorted(vector.items())]})

            # P_+ Z is spanned by generator variables times the lower full Z,
            # including its decomposable elements.  This does not identify
            # the full kernel dimension with the number of minimal syzygies.
            positions = {label: j for j, label in enumerate(labels)}
            lower_coordinates = []
            for j, generator_weight in enumerate(weights):
                for syzygy in full_by_weight[weight-generator_weight]:
                    multiplied = {}
                    for (relation_index, monomial), coefficient in syzygy.items():
                        label = (relation_index, tuple(sorted(monomial+(j,))))
                        assert label in positions, ('syzygy multiplier basis', weight, label)
                        multiplied[positions[label]] = coefficient
                    # Each RREF kernel vector has exactly one nonzero free
                    # coordinate.  Account for its primitive normalization.
                    coordinates = {i: QQ.convert(multiplied[free])/QQ.convert(vector[free])
                                   for i, (free, vector) in enumerate(kernel)
                                   if multiplied.get(free)}
                    reconstructed = defaultdict(lambda: QQ.zero)
                    for i, coefficient in coordinates.items():
                        for col, a in kernel[i][1].items():
                            reconstructed[col] += coefficient*a
                    assert {col: c for col, c in reconstructed.items() if c} == multiplied, \
                        ('lower syzygy outside current kernel', weight)
                    lower_coordinates.append(coordinates)
            units = [{i: 1} for i in range(len(kernel))]
            _, quotient_pivots = exact_rref(lower_coordinates+units, range(len(kernel)))
            assert len(quotient_pivots) == len(kernel)
            lower_rank = sum(j < len(lower_coordinates) for j in quotient_pivots)
            selected = [j-len(lower_coordinates) for j in quotient_pivots
                        if j >= len(lower_coordinates)]
            assert len(selected) == len(kernel)-lower_rank
            minimal_basis_indices.extend(first_basis_index+j for j in selected)
            syzygy_rows.append({'weight': weight, 'coefficient_columns': len(columns),
                               'rank': len(pivots), 'dimension': len(kernel),
                               'lower_columns': len(lower_coordinates), 'lower_rank': lower_rank,
                               'minimal_dimension': len(selected),
                               'seconds': round(monotonic()-started, 3)})
            if kernel:
                print({'phase': 'first_syzygies', **syzygy_rows[-1]}, flush=True)
        relation_table = [[weight, [[c, [generators[j]['name'] for j in mon]]
                                   for mon, c in sorted(relation.items())]]
                          for weight, relation in zip(relation_weights, minimal)]
        data['first_syzygy_spaces'] = {
            'field': 'QQ', 'weight_bound': maximum,
            'relation_indexing': 'zero-based index in minimal_relations',
            'rows': syzygy_rows, 'basis': syzygy_basis,
            'minimal_basis_indices': minimal_basis_indices,
            'minimal_basis_representation': 'zero-based indices into basis; exact representatives are stored there',
            'total_dimension': len(syzygy_basis),
            'total_minimal_generators': len(minimal_basis_indices),
            'basis_binding': {'generator_table_sha256': table_digest(generator_table(generators)),
                              'minimal_relation_table_sha256': table_digest(relation_table),
                              'format': 'ordered names and weights with sorted exact coefficient tables'},
            'verification': {'input_syzygy_basis_reused': False,
                             'kernel_weights_recomputed': list(range(1, maximum+1)),
                             'identities_verified': True,
                             'lower_part': 'individual generator variables times lower full syzygy spaces',
                             'lower_kernel_coordinates_verified': True,
                             'minimal_quotients_verified': True},
            'first_nonzero_weight': next((r['weight'] for r in syzygy_rows if r['dimension']), None)}
    return data


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--invariants', type=Path, required=True)
    parser.add_argument('--generator-extension', type=Path, required=True)
    parser.add_argument('--max-weight', type=int, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--first-syzygies', action='store_true',
                        help='Compute full first-syzygy spaces and minimal quotients Z/(P_+ Z), with representatives.')
    args = parser.parse_args()
    result = calculate(args.invariants, args.generator_extension, args.max_weight,
                       args.first_syzygies)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    # Stream large coefficient certificates instead of holding a second full
    # JSON string in memory.  Replace the target only after the file is complete.
    pending_output = args.output.with_name(args.output.name + '.tmp')
    with pending_output.open('w') as output_stream:
        json.dump(result, output_stream, indent=2)
        output_stream.write('\n')
    pending_output.replace(args.output)
    print({'weight_bound': args.max_weight, 'generators': len(result['generators']),
           'full_relation_basis_size': len(result['relations']),
           'minimal_relations': len(result['minimal_relations'])}, flush=True)
