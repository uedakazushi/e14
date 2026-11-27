#!/usr/bin/env python3
"""Generate Q7 bases directly from 153 candidates in certified QQ algebras.

No previously selected quotient words are inputs.  In increasing weight, all
candidate generators times the already certified lower-degree bases are
eligible; only identical sorted words are deduplicated.  Reaching the exact
Hilbert dimension certifies a QQ basis.  The computation stops at its first
deficit, which may reflect the finite models rather than missing generators.

The family is certified over QQ by source_fiber_algebras.  Each retained
matrix minor is computed from actual word images, and optionally checked by
FLINT.  The generated basis images are stored in uint16, while products and
elimination use int64 with explicit overflow bounds.  The default scope is
weight<=136, coefficient degree<=29 (395 components including the unit).
"""

import argparse
from functools import lru_cache
import gzip
import hashlib
import json
from pathlib import Path
import random
import time

import numpy as np
import sympy as sp

from compute_even_quotient import Quotient, enc, variables, quotient_hilbert, source_generators
from source_fiber_algebras import make_fiber, specialize_b0
from verify_source_quotient import seven_source_equations

try:
    import flint
    from flint import nmod_mat
except ImportError:
    flint = None
    nmod_mat = None


def source_polynomial_values(source, fiber, prime):
    """Evaluate encoded source polynomials, returning [polynomial, coordinate]."""
    _, matrices, _, unit = fiber

    @lru_cache(None)
    def monomial(encoded):
        if not encoded:
            return unit
        index = next(i for i in range(15) if (encoded >> (7 * i)) & 127)
        return matrices[index] @ monomial(encoded - (1 << (7 * index))) % prime

    result = []
    for polynomial in source:
        value = np.zeros(len(unit), dtype=np.int64)
        for encoded, coefficient in polynomial['poly'].items():
            value = (value + coefficient * monomial(encoded)) % prime
        result.append(value)
    return np.asarray(result, dtype=np.int64)


def generator_matrices(values, fiber, prime):
    """Return the regular-representation matrices of the given element values."""
    return np.tensordot(values, fiber[2], axes=1) % prime


def certify_parameter_membership(source, generators_path):
    """Produce exact QQ expressions for all seven parameters in the candidates."""
    data = json.loads(Path(generators_path).read_text())
    integral = {}
    parities = {}
    for generator in data['generators']:
        parity = generator['weight'] % 2
        poly = {}
        for coefficient, monomial in generator['terms']:
            exponent = tuple(monomial[:-1]) + ((monomial[-1]-parity)//2,)
            key = enc(exponent)
            poly[key] = poly.get(key, 0) + coefficient
        integral[generator['name']] = poly
        parities[generator['name']] = parity

    def multiply(left, right):
        out = {}
        for m, c in left.items():
            for n, z in right.items():
                out[m+n] = out.get(m+n, 0) + c*z
        return {m: c for m, c in out.items() if c}

    low = [i for i, generator in enumerate(source) if generator['k'] <= 22]
    polynomials = {}
    for index in low:
        value = {0: 1}
        odd = 0
        for name in source[index]['word']:
            value = multiply(value, integral[name])
            odd += parities[name]
        assert odd % 2 == 0
        shift = enc((0,)*14 + (odd//2,))
        polynomials[index] = {m+shift: c for m, c in value.items()}

    @lru_cache(None)
    def words(d, e, minimum=0):
        if (d, e) == (0, 0):
            return ((),)
        result = []
        for i in low:
            g = source[i]
            if i >= minimum and g['d'] <= d and g['e'] <= e:
                assert g['d'] + g['e'] > 0
                result.extend((i,)+w for w in words(d-g['d'], e-g['e'], i))
        return tuple(result)

    witnesses = []
    degrees = [(2, 0), (1, 1), (3, 0), (0, 2), (2, 1), (1, 2), (1, 3)]
    for equation_index, (degree, equation) in enumerate(zip(degrees, seven_source_equations())):
        proposed = words(*degree)
        columns = []
        for word in proposed:
            value = {0: 1}
            for index in word:
                value = multiply(value, polynomials[index])
            columns.append(value)
        target = {enc(m): c for m, c in sp.Poly(equation, *variables, domain=sp.QQ).terms()}
        monomials = sorted(set(target).union(*(set(c) for c in columns)))
        matrix = sp.Matrix([[c.get(m, 0) for c in columns] for m in monomials])
        vector = sp.Matrix([target.get(m, 0) for m in monomials])
        solution, parameters = matrix.gauss_jordan_solve(vector)
        solution = solution.subs({parameter: 0 for parameter in parameters})
        assert matrix*solution == vector
        witnesses.append({'source_equation_index': equation_index, 'bidegree': list(degree),
                          'terms': [{'coefficient': str(c), 'candidate_word': list(w)}
                                    for w, c in zip(proposed, solution) if c]})
    return witnesses


def iter_fibers(args):
    """Yield certified chart algebras; the seed matches the Q7-96 comparison."""
    randomizer = random.Random(args.seed)
    families = [('a5', args.a5), ('b8', args.b8), ('b7', args.b7),
                ('b8_linear', getattr(args, 'b8_linear', 0))]
    for chart, count in families:
        for sample in range(count):
            parameters = [randomizer.randrange(1, 12) for _ in range(6)]
            jet = getattr(args, 'b7_jet_power', 0)
            if chart == 'b7' and not jet and sample == 0:
                parameters = [1, 1, 2, 3, 4, 5]
            fiber = make_fiber(chart, parameters, args.prime, jet)
            if chart == 'b7' and args.b7_b0_samples > 1:
                for value in range(1, args.b7_b0_samples + 1):
                    yield specialize_b0(fiber, value, args.prime)
            else:
                yield fiber


def exact_field_product(left, right, prime, exact_blas=False):
    """Return an integer dot product; optional binary64 is exact under the bound.

    Nonnegative entries <p and n*(p-1)^2 <2^53 ensure every binary64 product
    and partial sum is exactly representable, including with FMA.  The
    independent certificate checker can continue to use integer products.
    """
    left = np.asarray(left)
    right = np.asarray(right)
    assert left.shape[-1] == right.shape[-2]
    inner = left.shape[-1]
    assert inner*(prime-1)**2 < np.iinfo(np.int64).max
    if not exact_blas:
        return left @ right
    assert left.dtype.kind in 'iu' and right.dtype.kind in 'iu'
    assert int(left.min(initial=0)) >= 0 and int(left.max(initial=0)) < prime
    assert int(right.min(initial=0)) >= 0 and int(right.max(initial=0)) < prime
    assert inner*(prime-1)**2 < 2**53
    return (left.astype(np.float64) @ right.astype(np.float64)).astype(np.int64)


class DenseImageEchelon:
    """Incremental row space, with batch reduction against an identity minor.

    rows[:, pivots] is the identity.  Consequently a new row batch C reduces
    in one multiplication C - C[:,pivots] @ rows.  Only the small residual
    batch needs scalar elimination.  Selected indices refer to original
    incoming rows, not to linear combinations, so actual words are retained.
    """

    def __init__(self, width, prime, exact_blas=False):
        self.width = width
        self.prime = prime
        self.exact_blas = exact_blas
        self.rows = np.zeros((0, width), dtype=np.int64)
        self.pivots = []

    @property
    def rank(self):
        return len(self.pivots)

    def insert_batch(self, rows):
        p = self.prime
        work = np.asarray(rows, dtype=np.int64).copy()
        assert work.ndim == 2 and work.shape[1] == self.width
        assert max(self.rank, len(work), self.width) * p * p < np.iinfo(np.int64).max
        if self.rank:
            work = (work - exact_field_product(work[:, self.pivots], self.rows,
                                               p, self.exact_blas)) % p
        original = np.arange(len(work))
        new_pivots = []
        rank = 0
        for column in range(self.width):
            nonzero = np.flatnonzero(work[rank:, column])
            if not len(nonzero):
                continue
            pivot = rank + int(nonzero[0])
            work[[rank, pivot]] = work[[pivot, rank]]
            original[[rank, pivot]] = original[[pivot, rank]]
            work[rank] = work[rank] * pow(int(work[rank, column]), -1, p) % p
            coefficients = work[:, column].copy()
            coefficients[rank] = 0
            work = (work - coefficients[:, None] * work[rank]) % p
            new_pivots.append(column)
            rank += 1
            if rank == len(work):
                break
        if not rank:
            return []
        new_rows = work[:rank]
        assert not set(new_pivots).intersection(self.pivots)
        if self.rank:
            assert not np.any(new_rows[:, self.pivots])
            self.rows = (self.rows - exact_field_product(self.rows[:, new_pivots],
                                                         new_rows, p, self.exact_blas)) % p
        self.rows = np.concatenate((self.rows, new_rows), axis=0)
        self.pivots.extend(new_pivots)
        assert np.array_equal(self.rows[:, self.pivots], np.eye(self.rank, dtype=np.int64))
        return original[:rank].tolist()

    def certify_minor(self, selected_images):
        if not self.rank:
            return {'minor_rows': [], 'minor_determinant_mod_p': 1,
                    'minor_independently_recomputed': True}
        matrix = np.asarray(selected_images, dtype=np.int64)[:, self.pivots]
        assert matrix.shape == (self.rank, self.rank)
        if nmod_mat is not None:
            determinant = int(nmod_mat(matrix.tolist(), self.prime).det())
            independent = True
        else:
            # A separate square-matrix elimination, retaining original words.
            determinant = 1
            for i in range(self.rank):
                pivot = next(j for j in range(i, self.rank) if matrix[j, i])
                if i != pivot:
                    matrix[[i, pivot]] = matrix[[pivot, i]]
                    determinant = -determinant
                value = int(matrix[i, i])
                determinant = determinant * value % self.prime
                factors = matrix[i+1:, i] * pow(value, -1, self.prime) % self.prime
                matrix[i+1:, i:] = (matrix[i+1:, i:] - factors[:, None] * matrix[i, i:]) % self.prime
            independent = False
        assert determinant % self.prime
        return {'minor_rows': self.pivots, 'minor_determinant_mod_p': determinant,
                'minor_independently_recomputed': independent}


class FiberProducts:
    """Block diagonal multiplication, grouped by the size of each algebra."""

    def __init__(self, source, args, exact_blas=False):
        self.prime = args.prime
        self.exact_blas = exact_blas or getattr(args, 'exact_blas', False)
        self.infos = []
        matrices = []
        units = []
        for fiber in iter_fibers(args):
            info = fiber[0]
            values = source_polynomial_values(source, fiber, self.prime)
            matrices.append(generator_matrices(values, fiber, self.prime))
            units.append(fiber[3])
            self.infos.append(info)
            print({'fiber': len(self.infos), 'chart': info['chart'],
                   'dimension': info['dimension'], 'parameters': info['parameters'],
                   'QQ_certificate': info['QQ_certificate']}, flush=True)
        self.unit = np.concatenate(units).astype(np.uint16)
        self.width = len(self.unit)
        self.groups = []
        start = 0
        while start < len(matrices):
            end = start + 1
            size = matrices[start].shape[1]
            while end < len(matrices) and matrices[end].shape[1] == size:
                end += 1
            offset = sum(len(u) for u in units[:start])
            group = np.stack(matrices[start:end], axis=1)
            self.groups.append((slice(offset, offset+(end-start)*size), size, group))
            start = end
        self.zero_candidates = [i for i in range(len(source))
                                if all(not np.any(matrices[j][i]) for j in range(len(matrices)))]

    def multiply(self, generator_index, images):
        images = np.asarray(images, dtype=np.int64)
        answer = np.empty(images.shape, dtype=np.int64)
        count = len(images)
        for region, size, matrices in self.groups:
            block = images[:, region].reshape(count, -1, size).transpose(1, 2, 0)
            value = exact_field_product(matrices[generator_index], block,
                                        self.prime, self.exact_blas) % self.prime
            answer[:, region] = value.transpose(2, 0, 1).reshape(count, -1)
        return answer


def write_certificate(path, result):
    payload = (json.dumps(result, separators=(',', ':')) + '\n').encode()
    if str(path).endswith('.gz'):
        payload = gzip.compress(payload, mtime=0)
    path = Path(path)
    temporary = path.with_suffix(path.suffix + '.partial')
    temporary.write_bytes(payload)
    temporary.replace(path)


def run(args):
    start = time.monotonic()
    assert sp.isprime(args.prime) and 2 < args.prime < 65536
    assert 4 <= args.max_weight <= 136 and 1 <= args.max_total <= 34
    assert 1 <= args.b7_b0_samples < args.prime and args.batch_size > 0
    source, binding = source_generators(args.generators, args.module, Quotient([], args.prime))
    assert len(source) == 153
    parameter_membership = certify_parameter_membership(source, args.generators)
    products = FiberProducts(source, args)
    hilbert = quotient_hilbert(7)
    points = sorted([(d, e) for d in range(args.max_total+1)
                     for e in range(args.max_total+1-d)
                     if 0 < 4*d+6*e <= args.max_weight], key=lambda x: (4*x[0]+6*x[1], x[0]))
    basis_words = {(0, 0): [()]}
    basis_images = {(0, 0): products.unit.reshape(1, -1)}
    target_dimension = 1 + sum(hilbert(d, e) for d, e in points)
    result = {
        'schema': 'e14-even-seven-direct-fiber-generation-v1',
        'field_prime': args.prime, 'prefix': 7, 'max_weight': args.max_weight,
        'max_total': args.max_total, 'input_binding': binding,
        'input_files': {name: hashlib.sha256(Path(path).read_bytes()).hexdigest()
                        for name, path in [('generators', args.generators), ('module', args.module)]},
        'candidate_words': [g['word'] for g in source],
        'candidate_bidegrees': [[g['d'], g['e']] for g in source],
        'QQ_algebras_certified': True, 'fibers': products.infos,
        'family_counts': {name: getattr(args, name) for name in ['a5', 'b8', 'b7']},
        'seed': args.seed, 'b7_b0_samples': args.b7_b0_samples,
        'basis_proposals_from_previous_quotient': False,
        'candidate_products': 'all generators times certified lower bases; identical words deduplicated',
        'zero_candidate_images': products.zero_candidates,
        'all_target_ranks_attained': False, 'global_generation_proved': False,
        'target_components_including_unit': len(points)+1,
        'target_dimension_including_unit': target_dimension,
        'unit_included_separately': True, 'rows': [],
        'matrix_product_backend': 'exact-binary64-blas' if args.exact_blas else 'integer',
        'software': {'numpy': np.__version__, 'sympy': sp.__version__,
                     'python_flint': flint.__version__ if flint is not None else None},
        'parameter_membership_QQ': parameter_membership,
        'global_generation_theorem_dependencies': ['inv:finite-fiber-generation',
                                                    'inv:compressed-even-generation'],
    }
    save_after = time.monotonic()
    zero = set(products.zero_candidates)
    for d, e in points:
        block_start = time.monotonic()
        expected = hilbert(d, e)
        assert expected >= 0
        echelon = DenseImageEchelon(products.width, args.prime, args.exact_blas)
        selected_words = []
        selected_images = []
        seen = set()
        tested = 0
        for generator_index, generator in enumerate(source):
            if echelon.rank == expected:
                break
            lower = (d-generator['d'], e-generator['e'])
            if generator_index in zero or lower not in basis_words:
                continue
            words = basis_words[lower]
            lower_images = basis_images[lower]
            pending_indices = []
            pending_words = []
            for index, word in enumerate(words):
                product_word = tuple(sorted((generator_index,)+word))
                if product_word in seen:
                    continue
                seen.add(product_word)
                pending_indices.append(index)
                pending_words.append(product_word)
                if len(pending_indices) == args.batch_size or index == len(words)-1:
                    images = products.multiply(generator_index, lower_images[pending_indices])
                    chosen = echelon.insert_batch(images)
                    tested += len(pending_indices)
                    assert echelon.rank <= expected, (d, e, echelon.rank, expected)
                    selected_words.extend(pending_words[i] for i in chosen)
                    selected_images.extend(images[i].astype(np.uint16) for i in chosen)
                    pending_indices = []
                    pending_words = []
                    if echelon.rank == expected:
                        break
            # The last lower word can be a duplicate; flush any earlier remainder.
            if pending_indices and echelon.rank < expected:
                images = products.multiply(generator_index, lower_images[pending_indices])
                chosen = echelon.insert_batch(images)
                tested += len(pending_indices)
                assert echelon.rank <= expected
                selected_words.extend(pending_words[i] for i in chosen)
                selected_images.extend(images[i].astype(np.uint16) for i in chosen)
        rank = echelon.rank
        minor = echelon.certify_minor(selected_images)
        row = {'d': d, 'e': e, 'k': 4*d+6*e, 'expected': expected, 'rank': rank,
               'basis_words': [list(w) for w in selected_words], **minor,
               'candidate_products_tested': tested,
               'all_candidate_products_exhausted': rank < expected,
               'seconds': time.monotonic()-block_start}
        result['rows'].append(row)
        print({key: row[key] for key in ['d', 'e', 'k', 'expected', 'rank',
                                        'candidate_products_tested', 'seconds']}, flush=True)
        if rank < expected:
            result['first_deficit'] = {'d': d, 'e': e, 'k': row['k'], 'rank': rank,
                                       'expected': expected,
                                       'interpretation': 'finite-model information loss or candidate insufficiency; undecided'}
            break
        basis_words[d, e] = selected_words
        basis_images[d, e] = (np.stack(selected_images) if rank else
                              np.zeros((0, products.width), dtype=np.uint16))
        if time.monotonic()-save_after >= args.checkpoint_seconds:
            result['seconds'] = time.monotonic()-start
            write_certificate(args.output, result)
            save_after = time.monotonic()
    result['all_target_ranks_attained'] = len(result['rows']) == len(points) and 'first_deficit' not in result
    result['complete'] = result['all_target_ranks_attained']
    result['global_generation_proved'] = (result['complete'] and args.max_weight == 136
                                           and args.max_total >= 29 and len(parameter_membership) == 7)
    result['certified_components_including_unit'] = 1 + sum(r['rank'] == r['expected'] for r in result['rows'])
    result['certified_dimension_including_unit'] = 1 + sum(r['rank'] for r in result['rows'] if r['rank'] == r['expected'])
    result['seconds'] = time.monotonic()-start
    write_certificate(args.output, result)
    print({key: result.get(key) for key in ['all_target_ranks_attained',
           'certified_components_including_unit', 'certified_dimension_including_unit',
           'first_deficit', 'seconds']}, flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--generators', required=True)
    parser.add_argument('--module', required=True)
    parser.add_argument('--output', required=True)
    parser.add_argument('--prime', type=int, default=32003)
    parser.add_argument('--max-weight', type=int, default=136)
    parser.add_argument('--max-total', type=int, default=29)
    parser.add_argument('--a5', type=int, default=64)
    parser.add_argument('--b8', type=int, default=64)
    parser.add_argument('--b7', type=int, default=3)
    parser.add_argument('--b7-b0-samples', type=int, default=6)
    parser.add_argument('--seed', type=int, default=783212)
    parser.add_argument('--batch-size', type=int, default=64)
    parser.add_argument('--checkpoint-seconds', type=int, default=60)
    parser.add_argument('--exact-blas', action='store_true',
                        help='use exact binary64 matrix products after range and inner-product bounds')
    run(parser.parse_args())
