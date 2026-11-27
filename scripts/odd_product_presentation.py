#!/usr/bin/env python3
"""Exact QQ expressions for odd-generator products in the 153 even generators.

The calculation is split by (quintic degree, octic degree).  Full products
are computed on the b7=0,c=1 chart; a finite-field rank is used only to
select a coefficient minor.  Rational coefficients are solved exactly,
then every equality is checked in ZZ[a0,...,a5,b0,...,b7,c] after clearing
denominators.  Neither a source quotient nor a modular equality is used as
the certificate.  The output is a product table, not a presentation of A.
"""

import argparse
import hashlib
import json
import resource
import sys
from collections import defaultdict
from functools import lru_cache
from itertools import combinations, combinations_with_replacement
from math import lcm
from pathlib import Path
from time import monotonic

import numpy as np
from flint import fmpq, fmpq_mat, fmpz_mpoly_ctx, nmod_mat

from compute_boundary_module import derivative
from compute_even_module import generator_table_binding
from verify_parity_completion import even_bigraded_dimension


def matrix_pivots(matrix):
    reduced, rank = matrix.rref()
    return echelon_pivots(reduced, rank)


def echelon_pivots(reduced, rank):
    answer, start = [], 0
    for row in range(rank):
        while not reduced[row, start]:
            start += 1
        answer.append(start)
        start += 1
    return answer


@lru_cache(None)
def compositions(total, length):
    if length == 1:
        return ((total,),)
    return tuple((first,)+tail for first in range(total+1)
                 for tail in compositions(total-first, length-1))


@lru_cache(None)
def octic_chart_monomials(target, count_bound, position=0):
    if target < 0:
        return ()
    if position == 7:
        return ((),) if target == 0 else ()
    weight = 8-position
    return tuple((power,)+tail
                 for power in range(min(count_bound, target//weight)+1)
                 for tail in octic_chart_monomials(target-power*weight,
                                                   count_bound-power, position+1))


def chart_coordinates(d, e):
    """All b7=0,c=1 monomials compatible with weight/ell and bidegree.

    The omitted c exponent is 2(e-sum(b)).  Ell=0 is equivalent to
    sum((4-i)*a_i)+sum((8-j)*b_j)=2e, with sum(a)=d and sum(b)<=e.
    No chart product has to be expanded to determine these coordinates.
    """
    return sorted(a+b for a in compositions(d, 6)
                  for b in octic_chart_monomials(2*e-sum((4-i)*x for i, x in enumerate(a)), e))


def field_product(left, right, prime, exact_blas):
    inner = left.shape[-1]
    assert inner == right.shape[0] and inner*(prime-1)**2 < 2**63
    if not exact_blas:
        return left @ right
    # Every product and partial sum is an exactly representable binary64
    # integer.  This changes only minor selection, not the final ZZ check.
    assert inner*(prime-1)**2 < 2**53
    assert left.min(initial=0) >= 0 and left.max(initial=0) < prime
    assert right.min(initial=0) >= 0 and right.max(initial=0) < prime
    return (left.astype(np.float64) @ right.astype(np.float64)).astype(np.int64)


class BatchedColumnBasis:
    """Greedy column selection without holding all candidate polynomials.

    Rows are transposed source coefficient columns.  The maintained rows
    have an identity minor.  FLINT selects the first independent incoming
    rows, preserving the same candidate order as a single full RREF.
    """

    def __init__(self, width, prime, exact_blas):
        self.width, self.prime, self.exact_blas = width, prime, exact_blas
        self.rows = np.zeros((0, width), dtype=np.int64)
        self.pivots = []

    @property
    def rank(self):
        return len(self.pivots)

    def insert(self, incoming):
        work = np.asarray(incoming, dtype=np.int64)
        p = self.prime
        assert work.ndim == 2 and work.shape[1] == self.width
        if self.rank:
            work = (work-field_product(work[:, self.pivots], self.rows, p, self.exact_blas)) % p
        if not np.any(work):
            return []
        selected = matrix_pivots(nmod_mat(work.tolist(), p).transpose())
        reduced, rank = nmod_mat(work[selected].tolist(), p).rref()
        assert rank == len(selected)
        new_pivots = echelon_pivots(reduced, rank)
        new_rows = np.array(reduced.tolist(), dtype=np.int64)
        assert not set(new_pivots).intersection(self.pivots)
        if self.rank:
            assert not np.any(new_rows[:, self.pivots])
            self.rows = (self.rows-field_product(self.rows[:, new_pivots], new_rows,
                                                 p, self.exact_blas)) % p
        self.rows = np.concatenate((self.rows, new_rows), axis=0)
        self.pivots.extend(new_pivots)
        assert np.array_equal(self.rows[:, self.pivots], np.eye(self.rank, dtype=np.int64))
        return selected


def run(args):
    started = monotonic()
    source = json.loads(args.generators.read_text())
    module = json.loads(args.module.read_text())
    binding = generator_table_binding(source['generators'])
    assert binding == module['generator_table_binding']
    words = [word for row in module['algebra_indecomposable_rows']
             for word in row['representatives']]
    assert len(source['generators']) == 232 and len(words) == 153
    source_names = tuple('a'+str(i) for i in range(6))+tuple('b'+str(i) for i in range(8))+('c',)
    full_ctx = fmpz_mpoly_ctx.get(source_names, 'lex')
    chart_ctx = fmpz_mpoly_ctx.get(source_names[:13], 'lex')
    full, chart, gradings = {}, {}, {}
    weights, ells = [4]*6+[6]*8+[3], list(range(-4, 2))+list(range(-6, 2))+[1]
    for g in source['generators']:
        name, weight = g['name'], g['weight']
        assert name not in full
        terms, reduced, dp = defaultdict(int), defaultdict(int), defaultdict(int)
        degrees = set()
        for coefficient, m in g['terms']:
            assert type(coefficient) is int and coefficient
            assert len(m) == 15 and all(type(x) is int and x >= 0 for x in m)
            assert sum(x*w for x, w in zip(m, weights)) == weight
            assert sum(x*w for x, w in zip(m, ells)) == 0
            assert m[14] % 2 == weight % 2
            degrees.add(sum(m[:6]))
            terms[tuple(m)] += coefficient
            if not m[13]:
                reduced[tuple(m[:13])] += coefficient
            for mon, scalar in derivative(m).items():
                dp[mon] += coefficient*scalar
        assert len(degrees) == 1 and not any(dp.values())
        full[name] = full_ctx.from_dict({m: c for m, c in terms.items() if c})
        chart[name] = chart_ctx.from_dict({m: c for m, c in reduced.items() if c})
        assert full[name] and chart[name]
        d = degrees.pop()
        assert (weight-4*d-3*(weight % 2)) % 6 == 0
        gradings[name] = (weight, d)

    even_full, even_chart, degrees = [], [], []
    for word in words:
        p, q, weight, d = full_ctx.constant(1), chart_ctx.constant(1), 0, 0
        assert word and all(name in full for name in word)
        for name in word:
            p *= full[name]
            q *= chart[name]
            weight += gradings[name][0]
            d += gradings[name][1]
        assert weight % 2 == 0 and (weight-4*d) % 6 == 0
        e = (weight-4*d)//6
        assert d >= 0 and e >= 0 and d+e > 0
        even_full.append(p)
        even_chart.append(q)
        degrees.append((d, e))

    @lru_cache(None)
    def monomials(d, e, start=0):
        if d == e == 0:
            return ((),)
        return tuple((j,)+tail for j in range(start, len(words))
                     if degrees[j][0] <= d and degrees[j][1] <= e
                     for tail in monomials(d-degrees[j][0], e-degrees[j][1], j))

    @lru_cache(maxsize=2048)
    def chart_word(word):
        return chart_ctx.constant(1) if not word else even_chart[word[0]]*chart_word(word[1:])

    @lru_cache(maxsize=2048)
    def full_word(word):
        return full_ctx.constant(1) if not word else even_full[word[0]]*full_word(word[1:])

    odd = [g['name'] for g in source['generators'] if g['weight'] % 2]
    assert len(odd) == 103
    pairs = defaultdict(list)
    for left, right in combinations_with_replacement(odd, 2):
        weight = gradings[left][0]+gradings[right][0]
        d = gradings[left][1]+gradings[right][1]
        assert (weight-4*d) % 6 == 0
        if weight <= args.max_weight:
            pairs[(weight, d, (weight-4*d)//6)].append((left, right))
    expected_count = sum(map(len, pairs.values()))
    result = {
        'schema': 'e14-exact-odd-products-v1',
        'scope': 'all unordered odd-generator pairs up to the stated weight',
        'coefficient_field': 'QQ', 'max_weight': args.max_weight,
        'input_files': {'generators': hashlib.sha256(args.generators.read_bytes()).hexdigest(),
                        'module': hashlib.sha256(args.module.read_bytes()).hexdigest()},
        'input_binding': binding, 'candidate_words': words,
        'odd_generators': odd,
        'prime_for_minor_selection_only': args.prime,
        'minor_selection_batch_size': args.batch_size,
        'minor_selection_exact_blas': bool(args.exact_blas),
        'expected_pairs': expected_count, 'expected_blocks': len(pairs),
        'blocks': [], 'relations': [], 'complete': False,
        'full_source_identities_verified': False,
        'all_5356_odd_products_computed': False,
    }
    previous = defaultdict(list)
    if args.resume:
        old = json.loads(args.resume.read_text())
        assert old['schema'] == result['schema'] and old['coefficient_field'] == 'QQ'
        assert old['input_files'] == result['input_files']
        assert old['input_binding'] == binding and old['candidate_words'] == words
        for relation in old['relations']:
            key = (relation['weight'], relation['d'], relation['e'])
            if key in pairs:
                previous[key].append(relation)
        result['resume_sha256_for_provenance_only'] = hashlib.sha256(args.resume.read_bytes()).hexdigest()

    def verify_relation(relation, weight, d, e):
        left, right = relation['pair']
        assert left in odd and right in odd
        assert gradings[left][0]+gradings[right][0] == weight
        assert gradings[left][1]+gradings[right][1] == d
        assert (relation['weight'], relation['d'], relation['e']) == (weight, d, e)
        terms = []
        for text, word in relation['terms']:
            assert all(type(i) is int and 0 <= i < len(words) for i in word)
            assert tuple(sum(degrees[i][j] for i in word) for j in range(2)) == (d, e)
            coefficient = fmpq(text)
            assert coefficient
            terms.append((coefficient, tuple(word)))
        assert terms
        denominator = lcm(*(int(c.denominator) for c, _ in terms))
        reconstructed = full_ctx.constant(0)
        for coefficient, word in terms:
            reconstructed += int(coefficient*denominator)*full_word(word)
        assert reconstructed == denominator*full[left]*full[right], (left, right)

    # Over F_p, a discarded word is a linear combination of earlier
    # selected words as a full chart polynomial, not just on selected rows.
    # Products of those polynomial relations preserve the modular span.
    # Lexicographic order on words of a fixed positive weight is compatible
    # with multiplication, so their leading monomials may be skipped.
    # This does NOT assert QQ dependence on the earlier words: a prefix can
    # have a rank drop modulo p.  The final full-dimensional minor, QQ
    # solve and original-source ZZ identity checks provide the QQ result.
    leading_words = defaultdict(set)

    def admissible(word):
        return not any(part in bad for length, bad in leading_words.items()
                       if length <= len(word) for part in combinations(word, length))

    def save():
        args.output.parent.mkdir(parents=True, exist_ok=True)
        temporary = args.output.with_suffix(args.output.suffix+'.tmp')
        temporary.write_text(json.dumps(result, separators=(',', ':'))+'\n')
        temporary.replace(args.output)

    for (weight, d, e), block_pairs in sorted(pairs.items()):
        block_start = monotonic()
        candidates = monomials(d, e)
        dimension = even_bigraded_dimension(d, e)
        retained = tuple(word for word in candidates if admissible(word)) if args.batch_size else candidates
        if args.batch_size:
            coordinates = chart_coordinates(d, e)
            lookup = {m: i for i, m in enumerate(coordinates)}
            echelon = BatchedColumnBasis(len(coordinates), args.prime, args.exact_blas)
            basis_words = []
            for offset in range(0, len(retained), args.batch_size):
                batch_words = retained[offset:offset+args.batch_size]
                incoming = np.zeros((len(batch_words), len(coordinates)), dtype=np.int64)
                for j, word in enumerate(batch_words):
                    for mon, coefficient in chart_word(word).to_dict().items():
                        incoming[j, lookup[mon]] = int(coefficient) % args.prime
                selected = echelon.insert(incoming)
                basis_words.extend(batch_words[i] for i in selected)
                assert echelon.rank <= dimension
                if echelon.rank == dimension:
                    break
            assert echelon.rank == dimension, (weight, d, e, echelon.rank, dimension)
            rows = [coordinates[i] for i in echelon.pivots]
            del echelon, incoming
            selected_words = set(basis_words)
            for word in retained:
                if word not in selected_words:
                    leading_words[len(word)].add(word)
        else:
            polynomials = [chart_word(word).to_dict() for word in candidates]
            coordinates = sorted(set().union(*(p.keys() for p in polynomials)))
            matrix = nmod_mat([[int(p.get(m, 0)) % args.prime for p in polynomials]
                               for m in coordinates], args.prime)
            selected = matrix_pivots(matrix)
            assert len(selected) == dimension, (weight, d, e, len(selected), dimension)
            basis = [polynomials[i] for i in selected]
            basis_words = [candidates[i] for i in selected]
            transpose = nmod_mat([[int(p.get(m, 0)) % args.prime for m in coordinates]
                                  for p in basis], args.prime)
            selected_rows = matrix_pivots(transpose)
            assert len(selected_rows) == dimension
            rows = [coordinates[i] for i in selected_rows]
            del polynomials, matrix, basis, transpose
        selection_seconds = monotonic()-block_start
        old_relations = previous.get((weight, d, e), [])
        expected_pairs = {tuple(pair) for pair in block_pairs}
        reusable = len(old_relations) == len(block_pairs) and {tuple(r['pair']) for r in old_relations} == expected_pairs
        counts = []
        if reusable:
            for relation in old_relations:
                verify_relation(relation, weight, d, e)
                result['relations'].append(relation)
                counts.append(len(relation['terms']))
        else:
            # Sparse assignment avoids constructing a second dense Python
            # list of QQ coefficients alongside a potentially large matrix.
            row_lookup = {m: i for i, m in enumerate(rows)}
            exact_matrix = fmpq_mat(dimension, dimension)
            for j, word in enumerate(basis_words):
                for mon, coefficient in chart_word(word).to_dict().items():
                    i = row_lookup.get(mon)
                    if i is not None:
                        exact_matrix[i, j] = coefficient
            rhs = fmpq_mat(dimension, len(block_pairs))
            for j, (left, right) in enumerate(block_pairs):
                for mon, coefficient in (chart[left]*chart[right]).to_dict().items():
                    i = row_lookup.get(mon)
                    if i is not None:
                        rhs[i, j] = coefficient
            coefficients = exact_matrix.solve(rhs, algorithm='dixon')
            assert exact_matrix*coefficients == rhs
            del exact_matrix, rhs
            for j, (left, right) in enumerate(block_pairs):
                nonzero = [(coefficients[i, j], basis_words[i]) for i in range(dimension)
                           if coefficients[i, j]]
                relation = {
                    'pair': [left, right], 'weight': weight, 'd': d, 'e': e,
                    'terms': [[str(c), list(word)] for c, word in nonzero],
                    'full_source_identity_verified': True,
                }
                verify_relation(relation, weight, d, e)
                result['relations'].append(relation)
                counts.append(len(nonzero))
            del coefficients
        block = {'weight': weight, 'd': d, 'e': e, 'dimension_A': dimension,
                 'candidate_monomials': len(candidates), 'source_chart_coordinates': len(coordinates),
                 'candidates_after_leading_filters': len(retained),
                 'basis_words': [list(word) for word in basis_words],
                 'minor_rows': [list(mon) for mon in rows],
                 'selection_seconds': round(selection_seconds, 3),
                 'resumed_identities_rechecked': reusable,
                 'pairs': len(block_pairs), 'relation_terms': sum(counts),
                 'maximum_relation_terms': max(counts),
                 'peak_rss_mib': round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
                                       /(1024 if sys.platform.startswith('linux') else 1024**2), 1),
                 'seconds': round(monotonic()-block_start, 3)}
        result['blocks'].append(block)
        print({k: v for k, v in block.items() if k not in ('basis_words', 'minor_rows')}, flush=True)
        save()
    assert len(result['relations']) == expected_count
    result['complete'] = True
    result['full_source_identities_verified'] = True
    result['all_5356_odd_products_computed'] = len(result['relations']) == 5356
    result['seconds'] = round(monotonic()-started, 3)
    save()
    print({k: result[k] for k in ('complete', 'all_5356_odd_products_computed', 'seconds')}, flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--generators', required=True, type=Path)
    parser.add_argument('--module', required=True, type=Path)
    parser.add_argument('--max-weight', type=int, default=58)
    parser.add_argument('--prime', type=int, default=32003)
    parser.add_argument('--batch-size', type=int, default=0,
                        help='bounded modular coefficient batches; 0 keeps the dense selector')
    parser.add_argument('--exact-blas', action='store_true',
                        help='use binary64 products with an exact integer bound for minor selection')
    parser.add_argument('--resume', type=Path,
                        help='reuse only bound-input QQ expressions, after full source replay')
    parser.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()
    assert 26 <= args.max_weight <= 102
    assert 0 <= args.batch_size <= 2048 and 2 < args.prime < 2**16
    run(args)
