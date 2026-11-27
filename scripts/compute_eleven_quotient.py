"""Certified multiplication from the seven-form to the eleven-form quotient.

Reconstruct the seven-form quotient in the faithful four-form source quotient.
An echelon basis records the coordinates of each retained source polynomial.
Multiplication by the four *fixed, exactly normalized* remaining forms is then
computed in these coordinates.  Nonzero modular minors certify the ranks over
QQ, since all coordinate inversions have denominators nonzero modulo p.

Output is a regenerable certificate, not a new assertion of global generation
unless the supplied seven-form certificate covers every weight through 136.
"""
import argparse
import hashlib
import json
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
from time import monotonic

import sympy as sp

from compute_even_quotient import (
    Quotient, Rank, a, b, build_gb, dec, enc, quotient_hilbert,
    source_generators, variables,
)
from compute_even_module import binary_power, source_transvectant
from verify_nullcone import octic_kernels
from verify_source_quotient import SOURCE_DEGREES, raising, seven_source_equations


def subtract_scaled(target, source, scalar, prime):
    for key, value in source.items():
        updated = (target.get(key, 0)-scalar*value) % prime
        if updated:
            target[key] = updated
        else:
            target.pop(key, None)


class CoordinateEchelon:
    """Rows paired with their images in a specified quotient basis."""
    def __init__(self, prime):
        self.prime = prime
        self.rows = {}

    def insert(self, polynomial, coordinates):
        value, image = dict(polynomial), dict(coordinates)
        while value:
            pivot = min(value)
            scalar = value[pivot]
            if pivot not in self.rows:
                inverse = pow(scalar, -1, self.prime)
                self.rows[pivot] = (
                    {key: coefficient*inverse % self.prime
                     for key, coefficient in value.items()},
                    {key: coefficient*inverse % self.prime
                     for key, coefficient in image.items()},
                )
                return pivot
            row, row_image = self.rows[pivot]
            subtract_scaled(value, row, scalar, self.prime)
            subtract_scaled(image, row_image, scalar, self.prime)
        assert not image, 'Conflicting quotient coordinates'
        return None

    def coordinates(self, polynomial):
        value, image = dict(polynomial), {}
        while value:
            pivot = min(value)
            assert pivot in self.rows, 'Source vector outside certified span'
            scalar = value[pivot]
            row, row_image = self.rows[pivot]
            subtract_scaled(value, row, scalar, self.prime)
            subtract_scaled(image, row_image, -scalar, self.prime)
        return image


def as_modular(expression, ring):
    polynomial = sp.Poly(expression, *variables, domain=sp.QQ)
    return ring.normal({enc(m): int(c.p)*pow(int(c.q), -1, ring.p) % ring.p
                        for m, c in polynomial.terms()})


@lru_cache(None)
def four_additional_equations():
    """Keep the paper's relative normalizations inside each of the four sums."""
    kernels, dimensions = octic_kernels(b)
    assert dimensions == [1, 2, 4, 6, 11, 16]
    f, g = list(reversed(a)), list(reversed(b))
    j18 = source_transvectant(binary_power(f, 3, 5), 15, g, 8, 5)
    j30 = source_transvectant(binary_power(f, 6, 8), 30, g, 8, 8)
    j22 = source_transvectant(binary_power(f, 4, 6), 20, g, 8, 6)
    j26 = source_transvectant(binary_power(f, 5, 7), 25, g, 8, 7)
    j24 = source_transvectant(binary_power(f, 3, 7), 15,
                             binary_power(g, 2, 7), 16, 7)
    shift = a[4]/(5*a[5])
    quintic = [sp.cancel(a[5]**(r-1)*sum(
        sp.binomial(i, 5-r)*a[i]*(-shift)**(i-5+r)
        for i in range(5-r, 6))) for r in (4, 5)]
    equations = (
        ('L18', 18, kernels[2]+j18, {(0, 3), (3, 1)}),
        ('L30', 30, kernels[11]+j30, {(0, 5), (6, 1)}),
        ('M36', 36, kernels[21]+kernels[22]+quintic[0]*quintic[1],
         {(0, 6), (9, 0)}),
        ('F48', 48, j22*j26+j24**2+kernels[6]**2,
         {(0, 8), (6, 4), (9, 2)}),
    )
    result = []
    for name, weight, expression, expected_support in equations:
        expression = sp.Poly(expression, *variables, domain=sp.QQ).as_expr()
        assert raising(expression) == 0
        pieces = defaultdict(dict)
        for monomial, coefficient in sp.Poly(expression, *variables).terms():
            d, e = sum(monomial[:6]), sum(monomial[6:])
            assert 4*d+6*e == weight
            assert sum((i-4)*monomial[i] for i in range(6))+sum(
                (j-6)*monomial[6+j] for j in range(9)) == 0
            pieces[d, e][monomial] = coefficient
        assert set(pieces) == expected_support
        result.append((name, weight, dict(pieces)))
    return tuple(result)


class SevenCoordinates:
    def __init__(self, four, seven, generators_path, module_path, native=False):
        assert four['complete'] and seven['complete']
        assert four['prefix'] == 4 and seven['prefix'] == 7
        assert seven['max_weight'] <= four['max_weight'] <= 136
        assert four['max_total'] < 64
        self.four, self.seven = four, seven
        self.prime = four['field_prime']
        assert self.prime == seven['field_prime'] and sp.isprime(self.prime)
        groebner, serialized = build_gb(4, self.prime)
        assert serialized == four['QQ_groebner']
        quotient_class = Quotient
        self.coordinate_class = CoordinateEchelon
        if native:
            from source_quotient_kernel import NativeQuotient, NativeCoordinateEchelon
            quotient_class = NativeQuotient
            self.coordinate_class = NativeCoordinateEchelon
        self.ring = (quotient_class(groebner, self.prime, compact=True)
                     if native else quotient_class(groebner, self.prime))
        for key, path in [('generators', generators_path), ('module', module_path)]:
            digest = hashlib.sha256(Path(path).read_bytes()).hexdigest()
            assert digest == four['input_files'][key] == seven['input_files'][key]
        self.generators, binding = source_generators(
            generators_path, module_path, self.ring)
        assert binding == four['input_binding'] == seven['input_binding']
        assert [g['word'] for g in self.generators] == four['candidate_words']
        assert four['candidate_words'] == seven['candidate_words']
        self.rows = {(r['d'], r['e']): r for r in seven['rows']}
        self.four_rows = {(r['d'], r['e']): r for r in four['rows']}
        self.basis_words = {(0, 0): [()]}
        self.basis_words.update({point: [tuple(w) for w in row['basis_words']]
                                 for point, row in self.rows.items()})
        self.extra = {i: as_modular(f, self.ring)
                      for i, f in enumerate(seven_source_equations()) if i >= 4}
        self.h4, self.h7 = quotient_hilbert(4), quotient_hilbert(7)
        self.replayed_blocks = set()

    @lru_cache(None)
    def word_value(self, word):
        if not word:
            return {0: 1}
        return self.ring.mul(self.generators[word[0]]['poly'], self.word_value(word[1:]))

    @lru_cache(None)
    def projection_keys(self, d, e):
        """Coordinates of the certified augmented minor of the seven quotient.

        Its columns are actual A4 elements, and its size is dim(A4).  Replaying
        every column below proves this projection is injective on that space.
        All original echelon pivots are retained, so their exact values must
        remain unchanged after projection.
        """
        if (d, e) == (0, 0):
            return frozenset({0})
        row = self.rows[d, e]
        pivots = row['ideal_pivot_monomials']+row['quotient_pivot_monomials']
        keys = frozenset(enc(tuple(m)) for m in pivots)
        assert len(keys) == len(pivots) == self.h4(d, e)
        return keys

    def project(self, d, e, polynomial):
        keys = self.projection_keys(d, e)
        return {m: c for m, c in polynomial.items() if m in keys}

    @lru_cache(None)
    def block(self, d, e):
        echelon = self.coordinate_class(self.prime)
        if (d, e) == (0, 0):
            assert echelon.insert({0: 1}, {0: 1}) == 0
            return echelon
        row = self.rows[d, e]
        dimension = self.h4(d, e)
        assert row['four_dimension'] == dimension
        assert row['expected'] == self.h7(d, e)
        assert len(row['ideal_basis_products']) == dimension-row['expected']
        assert len(row['basis_words']) == row['expected']
        for term, expected in zip(row['ideal_basis_products'], row['ideal_pivot_monomials']):
            equation_index = term['source_equation_index']
            equation = self.extra[equation_index]
            word = tuple(term['coefficient_word'])
            assert all(isinstance(i, int) and 0 <= i < len(self.generators) for i in word)
            fd, fe = SOURCE_DEGREES[equation_index]
            assert fd+sum(self.generators[i]['d'] for i in word) == d
            assert fe+sum(self.generators[i]['e'] for i in word) == e
            product = self.ring.mul(equation, self.word_value(word))
            assert echelon.insert(self.project(d, e, product), {}) == enc(tuple(expected))
        for index, (word, expected) in enumerate(zip(
                row['basis_words'], row['quotient_pivot_monomials'])):
            word = tuple(word)
            assert all(isinstance(i, int) and 0 <= i < len(self.generators) for i in word)
            assert sum(self.generators[i]['d'] for i in word) == d
            assert sum(self.generators[i]['e'] for i in word) == e
            assert echelon.insert(self.project(d, e, self.word_value(word)),
                                  {index: 1}) == enc(tuple(expected))
        assert len(echelon.rows) == dimension
        self.replayed_blocks.add((d, e))
        return echelon

    def coordinates(self, d, e, polynomial):
        return self.block(d, e).coordinates(self.project(d, e, polynomial))


def run(args):
    started = monotonic()
    four_path, seven_path = Path(args.input_four), Path(args.input_seven)
    four, seven = json.loads(four_path.read_text()), json.loads(seven_path.read_text())
    assert hashlib.sha256(four_path.read_bytes()).hexdigest() == seven['input_four_sha256']
    assert 0 < args.max_weight <= seven['max_weight']
    # The eleven-form path needs all coefficient bidegrees at each weight.
    assert seven['max_total'] >= args.max_weight//4
    model = SevenCoordinates(four, seven, args.generators, args.module, args.native)
    prime, ring = model.prime, model.ring
    rank_class = Rank
    if args.native:
        from source_quotient_kernel import NativeRank
        rank_class = NativeRank
    forms = []
    form_serial = []
    for name, weight, pieces in four_additional_equations():
        modular_pieces = {}
        for point, polynomial in pieces.items():
            modular_pieces[point] = ring.normal({
                enc(m): int(c.p)*pow(int(c.q), -1, prime) % prime
                for m, c in polynomial.items()})
        forms.append((name, weight, modular_pieces))
        form_serial.append({'name': name, 'weight': weight, 'pieces': [
            {'bidegree': list(point), 'terms': [[list(m), str(c)] for m, c in sorted(poly.items())]}
            for point, poly in sorted(pieces.items())]})
    points_by_weight = defaultdict(list)
    for (d, e), words in model.basis_words.items():
        if 4*d+6*e <= args.max_weight:
            assert len(words) == model.h7(d, e)
            points_by_weight[4*d+6*e].append((d, e))
    dimensions = [sum(model.h7(d, (k-4*d)//6) for d in range(k//4+1)
                      if (k-4*d) % 6 == 0) for k in range(args.max_weight+1)]
    hilbert = [dimensions]
    for _, weight, _ in forms:
        old = hilbert[-1]
        hilbert.append([value-(old[k-weight] if k >= weight else 0)
                        for k, value in enumerate(old)])
        assert min(hilbert[-1]) >= 0
    output = {
        'schema': 'e14-eleven-regular-source-quotient-v1', 'field_prime': prime,
        'input_four_sha256': hashlib.sha256(four_path.read_bytes()).hexdigest(),
        'input_seven_sha256': hashlib.sha256(seven_path.read_bytes()).hexdigest(),
        'input_binding': four['input_binding'], 'max_weight': args.max_weight,
        'four_exact_forms': form_serial, 'rows': [], 'complete': False,
        'source_coordinates': 'certified-seven-augmented-pivots',
        'global_even_generation_proved': False,
    }
    for k in range(0, args.max_weight+1, 2):
        block_start = monotonic()
        for d, e in sorted(points_by_weight[k]):
            model.block(d, e)
        labels = [(d, e, j) for d, e in sorted(points_by_weight[k])
                  for j in range(len(model.basis_words[d, e]))]
        assert len(labels) == dimensions[k]
        index = {label: j for j, label in enumerate(labels)}
        rank = rank_class(prime)
        ideal_products, ideal_pivots, stages, maps = [], [], [], []
        for form_index, (name, weight, pieces) in enumerate(forms):
            tested = 0
            if k >= weight:
                for d, e in sorted(points_by_weight[k-weight]):
                    for j, word in enumerate(model.basis_words[d, e]):
                        column = {}
                        for (fd, fe), polynomial in pieces.items():
                            product = ring.mul(polynomial, model.word_value(word))
                            coords = model.coordinates(d+fd, e+fe, product)
                            for local, coefficient in coords.items():
                                target = index[d+fd, e+fe, local]
                                column[target] = (column.get(target, 0)+coefficient) % prime
                        column = {i: c for i, c in column.items() if c}
                        if args.keep_maps:
                            maps.append({'form': form_index, 'source': [d, e, j],
                                         'coordinates': sorted(column.items())})
                        tested += 1
                        pivot = rank.insert(column)
                        if pivot is not None:
                            ideal_products.append({'form': form_index, 'source': [d, e, j]})
                            ideal_pivots.append(pivot)
            expected = dimensions[k]-hilbert[form_index+1][k]
            assert len(rank.rows) == expected, ('regular multiplication rank', k, name,
                                                len(rank.rows), expected)
            stages.append({'last_form': name, 'products_tested': tested,
                           'ideal_rank': expected, 'quotient_dimension': hilbert[form_index+1][k]})
        selected, selected_pivots = [], []
        for j, label in enumerate(labels):
            pivot = rank.insert({j: 1})
            if pivot is not None:
                selected.append({'seven_basis': list(label),
                                 'word': list(model.basis_words[label[:2]][label[2]])})
                selected_pivots.append(pivot)
        assert len(rank.rows) == dimensions[k] and len(selected) == hilbert[-1][k]
        row = {'weight': k, 'seven_dimension': dimensions[k],
               'eleven_dimension': len(selected), 'stages': stages,
               'ideal_basis_products': ideal_products, 'ideal_pivots': ideal_pivots,
               'basis_words': selected, 'quotient_pivots': selected_pivots,
               'seconds': round(monotonic()-block_start, 3)}
        if args.keep_maps:
            row['multiplication_columns'] = maps
        output['rows'].append(row)
        print({key: row[key] for key in ('weight', 'seven_dimension', 'eleven_dimension', 'seconds')}, flush=True)
        Path(args.output).write_text(json.dumps(output, indent=2)+'\n')
    output.update({'complete': True, 'global_even_generation_proved': args.max_weight == 136,
                   'total_seven_dimension': sum(dimensions),
                   'total_eleven_dimension': sum(hilbert[-1]),
                   'replayed_source_blocks': len(model.replayed_blocks),
                   'seconds': round(monotonic()-started, 3)})
    Path(args.output).write_text(json.dumps(output, indent=2)+'\n')
    print({key: output[key] for key in ('complete', 'total_seven_dimension',
                                      'total_eleven_dimension', 'seconds')}, flush=True)
    return output


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--input-four', required=True)
    parser.add_argument('--input-seven', required=True)
    parser.add_argument('--generators', required=True)
    parser.add_argument('--module', required=True)
    parser.add_argument('--output', required=True)
    parser.add_argument('--max-weight', type=int, default=72)
    parser.add_argument('--keep-maps', action='store_true')
    parser.add_argument('--native', action='store_true')
    run(parser.parse_args())
