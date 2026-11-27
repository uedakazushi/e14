#!/usr/bin/env python3
"""Construct actual odd eleven-parameter quotients through N7 coordinates.

For each target weight k>=59, the input N7 basis and its extra-ideal
columns give a certified coordinate map from the faithful four-source
quotient.  Multiply by the four exactly normalized forms L18,L30,M36,F48
in these coordinates, retaining all coefficient bidegrees at each weight.
The Hilbert targets for N8,...,N11 include the odd Koszul corrections;
ordinary regular-sequence subtraction is not used for this non-CM module.

Coefficients of weight>=59 use N7 basis words.  Lower coefficients use
actual N4 source-image words.  Their lost comparison kernel lies in
H0(N4) and is annihilated by A+, so it contributes zero to these products.
Every selected column is an actual product, and reaching each exact
ideal dimension proves completeness even without a prior spanning claim
for the chosen lower coefficient words.  No source-eleven kernel is used.

This is a producer with source-basis replay and exact dimension checks.
A Python/native comparison is useful implementation validation, but is
separate from an independent augmented-minor checker.
"""
import argparse
from collections import defaultdict
from functools import lru_cache
import hashlib
import json
from pathlib import Path
from time import monotonic

import sympy as sp

from compute_even_quotient import Quotient, Rank, build_gb, enc, source_generators, variables
from compute_eleven_quotient import CoordinateEchelon, four_additional_equations
from compute_odd_quotient import odd_four_dimension, odd_source_generators
from compute_odd_seven_quotient import odd_seven_dimension
from verify_odd_quotient_dimensions import odd_quotient_coefficients, SEVEN_WEIGHTS
from verify_source_quotient import seven_source_equations, SOURCE_DEGREES


class OddSevenCoordinates:
    def __init__(self, four, seven, generators_path, module_path, max_weight, native=False):
        assert four['schema'] == 'e14-odd-four-source-quotient-v1'
        assert seven['schema'] == 'e14-odd-seven-quotient-from-four-v1'
        assert four['complete'] and seven['complete']
        assert four['prefix'] == 4 and seven['prefix'] == 7
        assert seven['min_weight'] == 59
        assert 59 <= max_weight <= seven['max_weight'] <= four['max_weight'] <= 135
        assert four['max_total'] == seven['max_total']
        assert (max_weight-3)//4 <= four['max_total'] < 64
        assert four['previously_certified_R_bound'] == seven['previously_certified_R_bound'] == 58
        self.prime = four['field_prime']
        assert self.prime == seven['field_prime'] and sp.isprime(self.prime)
        for key, path in [('generators', generators_path), ('module', module_path)]:
            assert hashlib.sha256(Path(path).read_bytes()).hexdigest() == four['input_files'][key] == seven['input_files'][key]
        gb, serial = build_gb(4, self.prime)
        assert serial == four['QQ_groebner']
        quotient_class, self.coordinate_class = Quotient, CoordinateEchelon
        if native:
            from source_quotient_kernel import NativeQuotient, NativeCoordinateEchelon
            quotient_class, self.coordinate_class = NativeQuotient, NativeCoordinateEchelon
        self.ring = quotient_class(gb, self.prime, compact=True) if native else quotient_class(gb, self.prime)
        self.even, binding = source_generators(generators_path, module_path, self.ring)
        self.odd = odd_source_generators(generators_path, self.ring)
        assert len(self.even) == 153 and len(self.odd) == 103
        assert binding == four['input_binding'] == seven['input_binding']
        assert [g['word'] for g in self.even] == four['even_candidate_words'] == seven['even_candidate_words']
        assert [g['name'] for g in self.odd] == four['odd_candidate_names'] == seven['odd_candidate_names']
        self.rows = {(r['d'], r['e']): r for r in seven['rows'] if r['weight'] <= max_weight}
        self.four_rows = {(r['d'], r['e']): r for r in four['rows'] if r['weight'] <= max_weight}
        all_points = {(d, e) for d in range((max_weight-3)//4+1)
                      for e in range((max_weight-3)//6+1) if 4*d+6*e+3 <= max_weight}
        assert set(self.four_rows) == all_points
        assert set(self.rows) == {p for p in all_points if 4*p[0]+6*p[1]+3 >= 59}
        assert len(self.rows) == sum(r['weight'] <= max_weight for r in seven['rows'])
        assert len(self.four_rows) == sum(r['weight'] <= max_weight for r in four['rows'])
        self.basis_words = {}
        self.low_words = {}
        self.points_by_weight = defaultdict(list)
        self.low_points_by_weight = defaultdict(list)
        for point, row in self.four_rows.items():
            d, e = point
            k = 4*d+6*e+3
            assert row['weight'] == k
            assert row['quotient_dimension'] == odd_four_dimension(d, e)
            assert len(row['basis_words']) == row['source_image_rank'] <= row['quotient_dimension']
            words = [self.read_word(w, d, e) for w in row['basis_words']]
            if k < 59:
                self.low_words[point] = words
                self.low_points_by_weight[k].append(point)
        for point, row in self.rows.items():
            d, e = point
            assert row['weight'] == 4*d+6*e+3
            assert row['actual_quotient_basis_certified']
            assert row['quotient_dimension'] == row['quotient_rank_mod_p'] == odd_seven_dimension(d, e)
            assert len(row['basis_words']) == row['quotient_dimension']
            self.basis_words[point] = [self.read_word(w, d, e) for w in row['basis_words']]
            self.points_by_weight[row['weight']].append(point)
        self.extra = {}
        for i, equation in enumerate(seven_source_equations()):
            if i < 4:
                continue
            polynomial = sp.Poly(equation, *variables, domain=sp.QQ)
            self.extra[i] = self.ring.normal({enc(m): int(c.p)*pow(int(c.q), -1, self.prime) % self.prime
                                               for m, c in polynomial.terms()})
        self.replayed_blocks = set()

    def read_word(self, record, d, e):
        oi, word = record['odd'], tuple(record['even'])
        assert isinstance(oi, int) and 0 <= oi < len(self.odd)
        assert all(isinstance(i, int) and 0 <= i < len(self.even) for i in word)
        assert (self.odd[oi]['d']+sum(self.even[i]['d'] for i in word),
                self.odd[oi]['e']+sum(self.even[i]['e'] for i in word)) == (d, e)
        return oi, word

    @lru_cache(8192)
    def word_value(self, oi, word):
        if not word:
            return self.odd[oi]['poly']
        return self.ring.mul(self.even[word[0]]['poly'], self.word_value(oi, word[1:]))

    @lru_cache(None)
    def projection_keys(self, d, e):
        row = self.rows[d, e]
        keys = frozenset(enc(tuple(m)) for m in row['ideal_pivot_monomials']+row['quotient_pivot_monomials'])
        assert len(keys) == odd_four_dimension(d, e)
        return keys

    def project(self, d, e, polynomial):
        keys = self.projection_keys(d, e)
        return {m: c for m, c in polynomial.items() if m in keys}

    @lru_cache(None)
    def block(self, d, e):
        row = self.rows[d, e]
        dimension = odd_four_dimension(d, e)
        assert row['four_dimension'] == dimension
        assert row['ideal_dimension'] == row['ideal_rank_mod_p'] == dimension-odd_seven_dimension(d, e)
        assert len(row['ideal_basis_products']) == len(row['ideal_pivot_monomials']) == row['ideal_dimension']
        assert len(row['basis_words']) == len(row['quotient_pivot_monomials']) == row['quotient_dimension']
        echelon = self.coordinate_class(self.prime)
        for term, expected in zip(row['ideal_basis_products'], row['ideal_pivot_monomials']):
            i = term['source_equation_index']
            assert i in self.extra
            fd, fe = SOURCE_DEGREES[i]
            oi, word = self.read_word(term['coefficient_word'], d-fd, e-fe)
            product = self.ring.mul(self.extra[i], self.word_value(oi, word))
            assert echelon.insert(self.project(d, e, product), {}) == enc(tuple(expected))
        for index, ((oi, word), expected) in enumerate(zip(
                self.basis_words[d, e], row['quotient_pivot_monomials'])):
            assert echelon.insert(self.project(d, e, self.word_value(oi, word)), {index: 1}) == enc(tuple(expected))
        assert len(echelon.rows) == dimension
        self.replayed_blocks.add((d, e))
        return echelon

    def coordinates(self, d, e, polynomial):
        return self.block(d, e).coordinates(self.project(d, e, polynomial))

    def coefficient_words(self, k):
        if k >= 59:
            for point in sorted(self.points_by_weight[k]):
                for j, word in enumerate(self.basis_words[point]):
                    yield 7, (*point, j), word
        else:
            for point in sorted(self.low_points_by_weight[k]):
                for j, word in enumerate(self.low_words[point]):
                    yield 4, (*point, j), word


def run(args):
    started = monotonic()
    assert 59 <= args.max_weight <= 135 and args.max_weight % 2 == 1
    four_path, seven_path = Path(args.input_four), Path(args.input_seven)
    four, seven = json.loads(four_path.read_text()), json.loads(seven_path.read_text())
    four_digest = hashlib.sha256(four_path.read_bytes()).hexdigest()
    assert four_digest == seven['input_four_sha256']
    model = OddSevenCoordinates(four, seven, args.generators, args.module, args.max_weight, args.native)
    prime, ring = model.prime, model.ring
    rank_class = Rank
    if args.native:
        from source_quotient_kernel import NativeRank
        rank_class = NativeRank
    forms, form_serial = [], []
    for name, weight, pieces in four_additional_equations():
        modular = {point: ring.normal({enc(m): int(c.p)*pow(int(c.q), -1, prime) % prime
                                      for m, c in polynomial.items()})
                   for point, polynomial in pieces.items()}
        forms.append((name, weight, modular))
        form_serial.append({'name': name, 'weight': weight, 'pieces': [
            {'bidegree': list(point), 'terms': [[list(m), str(c)] for m, c in sorted(polynomial.items())]}
            for point, polynomial in sorted(pieces.items())]})
    hilbert = [odd_quotient_coefficients(SEVEN_WEIGHTS+tuple(f[1] for f in forms[:s]), args.max_weight)
               for s in range(5)]
    for k in range(59, args.max_weight+1, 2):
        assert sum(odd_seven_dimension(d, (k-3-4*d)//6)
                   for d in range((k-3)//4+1) if (k-3-4*d) % 6 == 0) == hilbert[0][k]
        assert all(hilbert[s][k] >= hilbert[s+1][k] for s in range(4))
    output = {
        'schema': 'e14-odd-eleven-quotient-from-seven-v1', 'field_prime': prime,
        'min_weight': 59, 'max_weight': args.max_weight, 'max_total': four['max_total'],
        'input_four_sha256': four_digest,
        'input_seven_sha256': hashlib.sha256(seven_path.read_bytes()).hexdigest(),
        'input_binding': four['input_binding'], 'input_files': four['input_files'],
        'previously_certified_R_bound': 58, 'four_exact_forms': form_serial,
        'source_coordinates': 'certified-odd-seven-augmented-pivots',
        'lower_coefficient_policy': 'N7 basis at weights>=59; actual N4 source-image words below59',
        'arithmetic_backend': 'native-exact' if args.native else 'python-reference',
        'rows': [], 'complete': False, 'global_odd_generation_proved': False,
    }
    for k in range(59, args.max_weight+1, 2):
        tick = monotonic()
        points = sorted(model.points_by_weight[k])
        for d, e in points:
            model.block(d, e)
        labels = [(d, e, j) for d, e in points for j in range(len(model.basis_words[d, e]))]
        assert len(labels) == hilbert[0][k]
        index = {label: j for j, label in enumerate(labels)}
        rank = rank_class(prime)
        products, ideal_pivots, stages, maps = [], [], [], []
        for form_index, (name, weight, pieces) in enumerate(forms):
            tested = 0
            expected = hilbert[0][k]-hilbert[form_index+1][k]
            for source_quotient, label, (oi, word) in model.coefficient_words(k-weight):
                if not args.keep_maps and len(rank.rows) == expected:
                    break
                d, e, j = label
                column = {}
                for (fd, fe), polynomial in pieces.items():
                    product = ring.mul(polynomial, model.word_value(oi, word))
                    coordinates = model.coordinates(d+fd, e+fe, product)
                    for local, coefficient in coordinates.items():
                        target = index[d+fd, e+fe, local]
                        column[target] = (column.get(target, 0)+coefficient) % prime
                column = {i: c for i, c in column.items() if c}
                provenance = {'form': form_index, 'source_quotient': source_quotient, 'source': list(label)}
                if args.keep_maps:
                    maps.append({**provenance, 'coordinates': sorted(column.items())})
                tested += 1
                pivot = rank.insert(column)
                if pivot is not None:
                    products.append(provenance)
                    ideal_pivots.append(pivot)
                    assert len(rank.rows) <= expected, ('exceeds corrected ideal dimension', k, name)
            assert len(rank.rows) == expected, ('corrected multiplication rank deficit', k, name,
                                               len(rank.rows), expected)
            stages.append({'last_form': name, 'products_tested': tested,
                           'ideal_rank': expected, 'quotient_dimension': hilbert[form_index+1][k]})
        selected, selected_pivots = [], []
        for j, label in enumerate(labels):
            pivot = rank.insert({j: 1})
            if pivot is not None:
                oi, word = model.basis_words[label[:2]][label[2]]
                selected.append({'seven_basis': list(label), 'word': {'odd': oi, 'even': list(word)}})
                selected_pivots.append(pivot)
        assert len(rank.rows) == hilbert[0][k] and len(selected) == hilbert[-1][k]
        row = {'weight': k, 'seven_dimension': hilbert[0][k], 'eleven_dimension': len(selected),
               'stages': stages, 'ideal_basis_products': products, 'ideal_pivots': ideal_pivots,
               'basis_words': selected, 'quotient_pivots': selected_pivots,
               'seconds': round(monotonic()-tick, 3)}
        if args.keep_maps:
            row['multiplication_columns'] = maps
        output['rows'].append(row)
        output['seconds'] = round(monotonic()-started, 3)
        Path(args.output).write_text(json.dumps(output, indent=2)+'\n')
        print({key: row[key] for key in ('weight', 'seven_dimension', 'eleven_dimension', 'seconds')}, flush=True)
    output.update({'complete': True,
                   'global_odd_generation_proved': args.max_weight == 135,
                   'total_seven_dimension': sum(hilbert[0][59:args.max_weight+1]),
                   'total_eleven_dimension': sum(hilbert[-1][59:args.max_weight+1]),
                   'replayed_source_blocks': len(model.replayed_blocks),
                   'seconds': round(monotonic()-started, 3)})
    Path(args.output).write_text(json.dumps(output, indent=2)+'\n')
    print({key: output[key] for key in ('complete', 'total_seven_dimension',
                                      'total_eleven_dimension', 'replayed_source_blocks', 'seconds')}, flush=True)
    return output


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input-four', required=True)
    parser.add_argument('--input-seven', required=True)
    parser.add_argument('--generators', required=True)
    parser.add_argument('--module', required=True)
    parser.add_argument('--output', required=True)
    parser.add_argument('--max-weight', type=int, default=67)
    parser.add_argument('--keep-maps', action='store_true')
    parser.add_argument('--native', action='store_true')
    run(parser.parse_args())
