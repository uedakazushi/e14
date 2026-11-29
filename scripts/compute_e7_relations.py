#!/usr/bin/env python3
"""Compute exact minimal E7 relations in a finite range of Hodge weights.

Run verify_e7_generators.py first to regenerate the 69 explicit generators.
Every source monomial is evaluated over QQ.  In each bidegree we calculate the
entire kernel I_k, then quotient by sum_i X_i I_{k-weight(X_i)}.  These are finite
degree results: they do not prove that the recorded minimal relations generate
the full, unbounded relation ideal.

The output contains all kernel-basis coefficients, the selected minimal
relations, exact ranks, and independent coefficient-expansion checks.  It is a
regenerable build artifact and should not be committed.
"""
from __future__ import annotations

import argparse
from bisect import insort
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
import gzip
import hashlib
import json
from math import gcd, lcm
from pathlib import Path
import resource
import sys
import time

from verify_e7_generators import Echelon, expected_bigraded, poly_mul, subtract_multiple

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_GENERATORS = ROOT / 'build/e7/minimal-generators.json'


def multiply_source_monomial(mon, index):
    result = list(mon)
    insort(result, index)
    return tuple(result)


def primitive_integer_relation(relation):
    """Normalize a nonzero rational relation, keeping its exact polynomial."""
    denominator = 1
    for coefficient in relation.values():
        denominator = lcm(denominator, coefficient.denominator)
    result = {m: int(c * denominator) for m, c in relation.items() if c}
    divisor = 0
    for coefficient in result.values():
        divisor = gcd(divisor, abs(coefficient))
    result = {m: c // divisor for m, c in result.items()}
    if result[min(result)] < 0:
        result = {m: -c for m, c in result.items()}
    return result


class FormalSpan:
    """Exact sparse QQ row span; monomial keys are sorted generator tuples."""

    def __init__(self):
        self.rows = {}

    def reduce(self, polynomial):
        remainder = {m: Fraction(c) for m, c in polynomial.items() if c}
        while remainder:
            pivot = min(remainder)
            if pivot not in self.rows:
                break
            subtract_multiple(remainder, self.rows[pivot], remainder[pivot])
        return remainder

    def insert(self, polynomial):
        remainder = self.reduce(polynomial)
        if not remainder:
            return False
        pivot = min(remainder)
        factor = remainder[pivot]
        self.rows[pivot] = {m: c / factor for m, c in remainder.items()}
        return True


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--generators', type=Path, default=DEFAULT_GENERATORS)
    parser.add_argument('--max-weight', type=int, default=40)
    parser.add_argument('--output', type=Path,
                        help='Default: build/e7/relations-wBOUND.json.gz; .gz enables compression.')
    parser.add_argument('--estimate-only', action='store_true')
    args = parser.parse_args()
    bound = args.max_weight
    if bound < 2 or bound % 2:
        parser.error('--max-weight must be an even positive integer at least 2')
    if not args.generators.exists():
        parser.error('Missing generator input. Run python scripts/verify_e7_generators.py first.')
    output = args.output or ROOT / f'build/e7/relations-w{bound}.json.gz'
    started = time.time()

    generator_bytes = args.generators.read_bytes()
    certificate = json.loads(generator_bytes)
    generators = certificate['selected_generators']
    assert len(generators) == certificate['number_minimal_generators'] == 69
    names = [g['source_name'] for g in generators]
    assert names == certificate['selected_source_names']
    assert len(set(names)) == 69
    weights = [g['weight'] for g in generators]
    bidegrees = [tuple(g['bidegree']) for g in generators]

    # Bind every explicit input polynomial to its original source restriction.
    source_bytes = (ROOT / 'certificates/inputs/generators.json.gz').read_bytes()
    source_hash = hashlib.sha256(source_bytes).hexdigest()
    manifest = json.loads((ROOT / 'certificates/manifest.json').read_text())
    binding = next(a for a in manifest['artifacts']
                   if a['archive'] == 'inputs/generators.json.gz')
    assert source_hash == binding['compressed_sha256'] == certificate['source_gzip_sha256']
    source = json.loads(gzip.decompress(source_bytes))
    originals = {g['name']: g for g in source['generators']}
    for g in generators:
        expected = {tuple(e[:-1]): c for c, e in originals[g['source_name']]['terms'] if not e[-1]}
        supplied = {tuple(e): c for c, e in g['terms']}
        assert expected == supplied
        assert originals[g['source_name']]['weight'] == g['weight']
        assert all((sum(e[:6]), sum(e[6:])) == tuple(g['bidegree']) for e in supplied)

    bits = max(4, (bound // 4).bit_length())
    polynomials = [{sum(e << (bits*j) for j, e in enumerate(exps)): coefficient
                    for coefficient, exps in g['terms']} for g in generators]

    # Enumerate all weighted source monomials, without imposing relations.
    monomials = [[] for _ in range(bound + 1)]
    monomials[0] = [()]
    degree_of = {(): (0, 0)}
    for i, (weight, (a, b)) in enumerate(zip(weights, bidegrees)):
        for k in range(weight, bound + 1):
            for mon in monomials[k - weight]:
                new = mon + (i,)
                monomials[k].append(new)
                c, d = degree_of[mon]
                degree_of[new] = (a + c, b + d)

    estimates = []
    for k in range(2, bound + 1, 2):
        blocks = Counter(degree_of[m] for m in monomials[k])
        expected = sum(expected_bigraded((k - 6*b) // 4, b)
                       for b in range(k // 6 + 1) if (k - 6*b) % 4 == 0)
        estimate = {'weight': k, 'source_monomials': len(monomials[k]),
                    'expected_image_dimension': expected,
                    'expected_kernel_dimension': len(monomials[k]) - expected,
                    'max_bidegree_source_columns': max(blocks.values(), default=0)}
        estimates.append(estimate)
    if args.estimate_only:
        print(json.dumps(estimates, indent=2))
        return

    @lru_cache(None)
    def evaluate(mon):
        if not mon:
            return {0: 1}
        return poly_mul(evaluate(mon[:-1]), polynomials[mon[-1]])

    @lru_cache(None)
    def evaluate_for_check(mon):
        # Expand in the reverse multiplication order, independently of evaluate.
        if not mon:
            return {0: 1}
        return poly_mul(polynomials[mon[0]], evaluate_for_check(mon[1:]))

    def check_relation(relation):
        total = {}
        for mon, coefficient in relation.items():
            subtract_multiple(total, evaluate_for_check(mon), -coefficient)
        assert not total, 'A relation failed independent coefficient expansion'

    kernels = {}  # (weight, a, b) -> full kernel basis over QQ, primitive integral rows
    output_relations = []
    records = []
    identity_checks = 0
    total_minimal = 0
    name_to_index = {name: i for i, name in enumerate(names)}

    for k in range(2, bound + 1, 2):
        before_weight = time.time()
        by_degree = defaultdict(list)
        for mon in monomials[k]:
            by_degree[degree_of[mon]].append(mon)
        block_records = []
        all_weight_minimal = []
        for b in range(k // 6 + 1):
            if (k - 6*b) % 4:
                continue
            a = (k - 6*b) // 4
            block_monomials = sorted(by_degree.get((a, b), []))
            expected_rank = expected_bigraded(a, b)
            if not block_monomials and not expected_rank:
                continue

            evaluation_span = Echelon()
            kernel_basis = []
            for mon in block_monomials:
                independent, relation = evaluation_span.insert(evaluate(mon), mon)
                if not independent:
                    assert relation and relation.get(mon) == 1
                    kernel_basis.append(primitive_integer_relation(relation))
            image_rank = len(evaluation_span.rows)
            assert image_rank == expected_rank, (k, a, b, image_rank, expected_rank)
            assert len(kernel_basis) == len(block_monomials) - image_rank
            # The new-column pivots make these relations a full independent kernel basis.
            kernel_span = FormalSpan()
            for relation in kernel_basis:
                assert kernel_span.insert(relation)

            lower_span = FormalSpan()
            lower_product_count = 0
            for i, (weight, (c, d)) in enumerate(zip(weights, bidegrees)):
                if weight >= k or c > a or d > b:
                    continue
                for lower_relation in kernels.get((k - weight, a - c, b - d), []):
                    product = {multiply_source_monomial(mon, i): coefficient
                               for mon, coefficient in lower_relation.items()}
                    assert not kernel_span.reduce(product)
                    lower_product_count += 1
                    lower_span.insert(product)
            lower_rank = len(lower_span.rows)

            minimal_ids = []
            basis_ids = []
            for j, relation in enumerate(kernel_basis, 1):
                minimal = lower_span.insert(relation)
                relation_id = f'R{k}_{a}_{b}_{j}'
                check_relation(relation)
                identity_checks += 1
                output_relations.append({
                    'id': relation_id, 'weight': k, 'bidegree': [a, b],
                    'minimal': minimal,
                    'terms': [{'coefficient': coefficient, 'monomial': [names[i] for i in mon]}
                              for mon, coefficient in sorted(relation.items())],
                })
                basis_ids.append(relation_id)
                if minimal:
                    minimal_ids.append(relation_id)
            assert len(lower_span.rows) == len(kernel_basis)
            assert len(minimal_ids) == len(kernel_basis) - lower_rank
            kernels[k, a, b] = kernel_basis

            if k == 28:
                # Compare with the previously verified first two relations.
                old = FormalSpan()
                for terms in certificate['first_relations']:
                    relation = {tuple(sorted(name_to_index[n] for n in t['monomial'])):
                                Fraction(*t['coefficient']) for t in terms}
                    degree = degree_of[next(iter(relation))]
                    if degree != (a, b):
                        continue
                    assert not kernel_span.reduce(relation)
                    old.insert(relation)
                assert len(old.rows) == len(kernel_basis)
            elif k < 28:
                assert not kernel_basis

            block_record = {
                'bidegree': [a, b], 'source_monomials': len(block_monomials),
                'evaluation_rank_QQ': image_rank, 'character_dimension': expected_rank,
                'kernel_dimension': len(kernel_basis), 'lower_relation_products': lower_product_count,
                'lower_relation_product_rank_QQ': lower_rank,
                'minimal_relation_count': len(minimal_ids),
                'kernel_basis_ids': basis_ids, 'minimal_relation_ids': minimal_ids,
            }
            block_records.append(block_record)
            all_weight_minimal.extend(minimal_ids)

        record = {
            'weight': k,
            'source_monomials': sum(x['source_monomials'] for x in block_records),
            'evaluation_rank_QQ': sum(x['evaluation_rank_QQ'] for x in block_records),
            'kernel_dimension': sum(x['kernel_dimension'] for x in block_records),
            'lower_relation_product_rank_QQ': sum(x['lower_relation_product_rank_QQ'] for x in block_records),
            'minimal_relation_count': len(all_weight_minimal),
            'minimal_relation_ids': all_weight_minimal,
            'bigraded_blocks': block_records,
        }
        total_minimal += len(all_weight_minimal)
        records.append(record)
        print(json.dumps({key: value for key, value in record.items()
                          if key not in ('bigraded_blocks', 'minimal_relation_ids')})
              + f' elapsed={time.time()-started:.3f}s weight_elapsed={time.time()-before_weight:.3f}s',
              flush=True)

    result = {
        'schema': 'e14-e7-finite-minimal-relations-v1',
        'date': '2026-11-29', 'maximum_weight': bound,
        'scope': 'Exact QQ kernels and minimal relation representatives only through the stated weight; no assertion of generation of the full unbounded relation ideal.',
        'method': 'Evaluate every source monomial in every bidegree over QQ; form the entire kernel; quotient by the exact QQ span of X_i times all lower-weight kernel bases; independently expand every recorded relation in reversed multiplication order.',
        'source_gzip_sha256': source_hash,
        'generators_json_sha256': hashlib.sha256(generator_bytes).hexdigest(),
        'generator_names': names, 'generator_weights': weights,
        'generator_bidegrees': bidegrees,
        'coefficient_exponent_encoding_bits': bits,
        'total_kernel_basis_rows': identity_checks,
        'total_minimal_relations': total_minimal,
        'independent_exact_identity_checks': identity_checks,
        'records': records,
        'relations': output_relations,
    }
    serialized = (json.dumps(result, indent=2) + '\n').encode()
    output.parent.mkdir(parents=True, exist_ok=True)
    if output.suffix == '.gz':
        output.write_bytes(gzip.compress(serialized, mtime=0))
    else:
        output.write_bytes(serialized)
    print(json.dumps({
        'maximum_weight': bound, 'total_minimal_relations': total_minimal,
        'exact_identity_checks': identity_checks,
        'output': str(output), 'output_bytes': output.stat().st_size,
        'uncompressed_bytes': len(serialized),
        'elapsed_seconds': time.time() - started,
        'max_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
                       / (1024 if sys.platform == 'darwin' else 1),
    }, indent=2), flush=True)


if __name__ == '__main__':
    main()
