#!/usr/bin/env python3
"""Certify ranks of Q7 candidate words in finite nonreduced source algebras.

This compares actual candidate words from a seven-quotient certificate with
the independently computed Hilbert dimensions.  A rank reaching its target
certifies that component over QQ.  A deficient rank is inconclusive: the
chosen finite quotients may lose information.  There is no assumption that
these fiber families are jointly faithful, and no global generation claim.

All finite algebras are rebuilt and certified over QQ by source_fiber_algebras.
A full b7 fiber uses commuting rational multiplication matrices, a cyclic
monomial basis, and source equations annihilating the unit; no unchecked
Groebner properties are assumed.  Other fibers use rational S-pair checks.
The output records parameters, Groebner hashes, and a nonzero minor per block.
Use --b7 1 --b7-jet-power 0 for the fixed full b7 sample (1,1,2,3,4,5).
--b7-b0-samples N reuses it at b0=1,...,N.  The seven source equations
are checked to be independent of b0, so this needs just one QQ audit.
Optional python-flint greatly accelerates exact rational arithmetic.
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

from compute_even_quotient import Quotient, quotient_hilbert, source_generators
from source_fiber_algebras import make_fiber, specialize_b0

try:
    import flint
    from flint import nmod_mat
except ImportError:
    flint = None
    nmod_mat = None


def rank_minor(matrix, prime):
    """Return rank and row/column indices of a nonzero original-matrix minor."""
    work = np.array(matrix, dtype=np.int64, copy=True)
    original_rows = np.arange(work.shape[0])
    columns = []
    determinant = 1
    rank = 0
    for column in range(work.shape[1]):
        nonzero = np.flatnonzero(work[rank:, column])
        if not len(nonzero):
            continue
        pivot = rank + int(nonzero[0])
        work[[rank, pivot]] = work[[pivot, rank]]
        original_rows[[rank, pivot]] = original_rows[[pivot, rank]]
        value = int(work[rank, column])
        determinant = determinant * value % prime
        if rank + 1 < len(work):
            factors = work[rank + 1:, column] * pow(value, -1, prime) % prime
            work[rank + 1:, column:] = (
                work[rank + 1:, column:]
                - factors[:, None] * work[rank, column:]
            ) % prime
        columns.append(column)
        rank += 1
        if rank == len(work):
            break
    selected_rows = original_rows[:rank].tolist()
    independently_checked = rank == 0
    if nmod_mat is not None and rank:
        original_minor = np.asarray(matrix)[np.ix_(selected_rows, columns)]
        # FLINT's determinant is independent of the NumPy row selection above.
        assert int(nmod_mat(original_minor.tolist(), prime).det()) == determinant
        independently_checked = True
    return {
        'rank': rank,
        'minor_rows': selected_rows,
        'minor_columns': columns,
        'minor_determinant_mod_p': determinant,
        'minor_independently_recomputed': independently_checked,
    }


def evaluate_words(source, rows, fiber, prime, vectors):
    info, matrices, tensor, unit = fiber
    dimension = len(unit)

    @lru_cache(None)
    def monomial(encoded):
        if not encoded:
            return unit
        index = next(i for i in range(15) if (encoded >> (7 * i)) & 127)
        return matrices[index] @ monomial(encoded - (1 << (7 * index))) % prime

    generator_values = []
    for generator in source:
        value = np.zeros(dimension, dtype=np.int64)
        for encoded, coefficient in generator['poly'].items():
            value = (value + coefficient * monomial(encoded)) % prime
        generator_values.append(value)
    generator_matrices = [np.tensordot(v, tensor, axes=1) % prime
                          for v in generator_values]

    @lru_cache(None)
    def word_value(word):
        if not word:
            return unit
        return generator_matrices[word[0]] @ word_value(word[1:]) % prime

    for row in rows:
        key = (row['d'], row['e'])
        columns = [word_value(tuple(w)) for w in row['basis_words']]
        matrix = (np.column_stack(columns) if columns else
                  np.zeros((dimension, 0), dtype=np.int64))
        vectors.setdefault(key, []).append(matrix)
    info['word_values'] = word_value.cache_info().currsize
    print({k: v for k, v in info.items() if k != 'standard_monomials'}, flush=True)
    return info


def run(args):
    start = time.monotonic()
    prime = args.prime
    assert sp.isprime(prime) and 2 < prime < 1000000
    assert 4 <= args.max_weight <= 136
    assert all(value >= 0 for value in [args.a5, args.b8, args.b7, args.b8_linear])
    assert args.a5 + args.b8 + args.b7 + args.b8_linear > 0
    assert 1 <= args.b7_b0_samples < prime
    source, binding = source_generators(
        args.generators, args.module, Quotient([], prime)
    )
    assert len(source) == 153
    certificate_bytes = Path(args.seven).read_bytes()
    if certificate_bytes[:2] == b'\x1f\x8b':
        certificate_bytes = gzip.decompress(certificate_bytes)
    certificate = json.loads(certificate_bytes)
    assert certificate['input_binding'] == binding
    assert [g['word'] for g in source] == certificate['candidate_words']
    assert args.max_weight <= certificate['max_weight']
    rows = [r for r in certificate['rows'] if r['k'] <= args.max_weight]
    expected_keys = {(d, e) for d in range(args.max_weight // 4 + 1)
                     for e in range(args.max_weight // 6 + 1)
                     if 0 < 4 * d + 6 * e <= args.max_weight}
    assert {(r['d'], r['e']) for r in rows} == expected_keys
    hilbert = quotient_hilbert(7)
    for row in rows:
        assert row['k'] == 4 * row['d'] + 6 * row['e']
        assert len(row['basis_words']) == row['expected'] == hilbert(row['d'], row['e'])
        for word in row['basis_words']:
            assert all(isinstance(i, int) and 0 <= i < len(source) for i in word)
            assert sum(source[i]['d'] for i in word) == row['d']
            assert sum(source[i]['e'] for i in word) == row['e']

    vectors = {}
    infos = []
    randomizer = random.Random(args.seed)
    families = [('a5', args.a5), ('b8', args.b8), ('b7', args.b7),
                ('b8_linear', args.b8_linear)]
    for chart, count in families:
        for sample_index in range(count):
            parameters = [randomizer.randrange(1, 12) for _ in range(6)]
            if chart == 'b7' and args.b7_jet_power == 0 and sample_index == 0:
                parameters = [1, 1, 2, 3, 4, 5]
            info, matrices, tensor, unit = make_fiber(
                chart, parameters, prime, args.b7_jet_power
            )
            fiber = (info, matrices, tensor, unit)
            b0_values = (range(1, args.b7_b0_samples + 1)
                         if chart == 'b7' and args.b7_b0_samples > 1 else [None])
            for b0_value in b0_values:
                sample = fiber if b0_value is None else specialize_b0(fiber, b0_value, prime)
                infos.append(evaluate_words(source, rows, sample, prime, vectors))

    output_rows = []
    for row in rows:
        key = (row['d'], row['e'])
        matrix = np.concatenate(vectors[key], axis=0)
        minor = rank_minor(matrix, prime)
        assert minor['rank'] <= row['expected']
        item = {'d': key[0], 'e': key[1], 'k': row['k'],
                'expected': row['expected'], 'basis_words': row['basis_words'], **minor}
        output_rows.append(item)
        if item['rank'] < item['expected']:
            print({'deficit': {k: item[k] for k in ['d', 'e', 'k', 'expected', 'rank']}},
                  flush=True)
    result = {
        'schema': 'e14-finite-source-fiber-ranks-v1',
        'field_prime': prime,
        'QQ_algebras_certified': True,
        'minor_verification_backend': 'flint-nmod-det' if nmod_mat is not None else None,
        'software': {'sympy': sp.__version__, 'numpy': np.__version__,
                     'python_flint': flint.__version__ if flint is not None else None},
        'generic_family_faithfulness_assumed': False,
        'global_generation_proved': False,
        'input_binding': binding,
        'candidate_words': [g['word'] for g in source],
        'basis_provenance_sha256': hashlib.sha256(certificate_bytes).hexdigest(),
        'input_files': {name: hashlib.sha256(Path(path).read_bytes()).hexdigest()
                        for name, path in [('generators', args.generators), ('module', args.module)]},
        'seed': args.seed,
        'family_counts': {'a5': args.a5, 'b8': args.b8, 'b7': args.b7,
                          'b8_linear': args.b8_linear},
        'b7_jet_power': args.b7_jet_power,
        'b7_b0_samples': args.b7_b0_samples,
        'max_weight': args.max_weight,
        'fibers': infos,
        'rows': output_rows,
        'full_blocks': sum(r['rank'] == r['expected'] for r in output_rows),
        'blocks': len(output_rows),
        'all_target_ranks_attained': all(r['rank'] == r['expected'] for r in output_rows),
        'seconds': time.monotonic() - start,
    }
    Path(args.output).write_text(json.dumps(result, indent=2) + '\n')
    print({k: result[k] for k in ['full_blocks', 'blocks', 'all_target_ranks_attained',
                                'max_weight', 'seconds']}, flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--generators', required=True)
    parser.add_argument('--module', required=True)
    parser.add_argument('--seven', required=True)
    parser.add_argument('--output', required=True)
    parser.add_argument('--prime', type=int, default=32003)
    parser.add_argument('--seed', type=int, default=783212)
    parser.add_argument('--max-weight', type=int, default=58)
    parser.add_argument('--a5', type=int, default=8)
    parser.add_argument('--b8', type=int, default=8)
    parser.add_argument('--b7', type=int, default=0)
    parser.add_argument('--b7-jet-power', type=int, default=0)
    parser.add_argument('--b7-b0-samples', type=int, default=1,
                        help='reuse each b7 algebra at b0=1,...,N (QQ certificate computed once)')
    parser.add_argument('--b8-linear', type=int, default=0)
    run(parser.parse_args())
