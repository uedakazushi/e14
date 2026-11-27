#!/usr/bin/env python3
"""Generate the odd seven-parameter quotient by finite QQ representations.

Start from all 103 odd candidates and multiply by the 153 even candidates.
Optional old basis words are only proposals to re-evaluate in the current
family; their old ranks and minors are not trusted.  At weights <=58 retain a
basis of the finite-field evaluation image, without calling it a basis of
the actual quotient.  Above58 demand the exact Koszul-corrected N7 dimension.
The source comparison may have finite-length kernel at low weights; no
low-weight injectivity is assumed.  For a fixed representation family,
discarding dependent evaluation images respects every later multiplication.

If the family or prime changes, the low image recursion again exhausts all
seeds and products unless the exact quotient dimension is attained.  An old
low image basis never supplies an assumption of spanning.  Above58 a full
proposal may be adopted only after recomputing its nonzero minor.  The global
conclusion additionally uses the published-in-repo
M generation bound135, coefficient degree28, and the known generation<=58;
see odd:finite-fiber-generation and odd:seven-compressed-generation.

Shared QQ algebra construction, element multiplication, row-space selection,
and independent minor determinants come from compute_even_fiber_generation.
"""

import argparse
from collections import defaultdict
import gzip
import hashlib
import json
from pathlib import Path
import time

import numpy as np
import sympy as sp

from compute_even_quotient import Quotient, source_generators
from compute_odd_quotient import odd_source_generators
from compute_odd_seven_quotient import odd_seven_dimension
from compute_even_fiber_generation import (
    DenseImageEchelon, FiberProducts, determinant_mod, flint,
    proposed_word_images, write_certificate,
)


def encode_proposed_words(words, even_count, odd_count):
    """Validate odd module words and encode exactly one odd source factor.

    Only the helper uses these combined indices.  Certificates and the actual
    module recursion retain their separate odd index and even word.
    """
    decoded, encoded = [], []
    for word in words:
        if not isinstance(word, dict):
            return None
        odd_index, even_word = word.get('odd'), word.get('even')
        if (not isinstance(odd_index, int) or not 0 <= odd_index < odd_count
                or not isinstance(even_word, list)
                or any(not isinstance(i, int) or not 0 <= i < even_count
                       for i in even_word)):
            return None
        even_word = tuple(even_word)
        if even_word != tuple(sorted(even_word)):
            return None
        decoded.append((odd_index, even_word))
        encoded.append(even_word + (even_count+odd_index,))
    return decoded, encoded


def run(args):
    started = time.monotonic()
    assert sp.isprime(args.prime) and 2 < args.prime < 65536
    assert 59 <= args.max_weight <= 135 and args.max_weight % 2 == 1
    assert 1 <= args.max_total <= 33
    assert 1 <= args.b7_b0_samples < args.prime and args.batch_size > 0
    assert min(args.a5, args.b8, args.b7) >= 0 and args.a5+args.b8+args.b7 > 0
    ring = Quotient([], args.prime)
    even, binding = source_generators(args.generators, args.module, ring)
    odd = odd_source_generators(args.generators, ring)
    assert len(even) == 153 and len(odd) == 103
    assert all(g['d']+g['e'] > 0 for g in even+odd)
    source = even+odd
    proposals = {}
    proposal_digest = None
    proposal_path = getattr(args, 'basis_proposals', None)
    if proposal_path:
        payload = Path(proposal_path).read_bytes()
        proposal_digest = hashlib.sha256(payload).hexdigest()
        seed = json.loads(gzip.decompress(payload) if str(proposal_path).endswith('.gz') else payload)
        assert seed['input_binding'] == binding
        assert seed['even_candidate_words'] == [g['word'] for g in even]
        assert seed['even_candidate_bidegrees'] == [[g['d'], g['e']] for g in even]
        assert seed['odd_candidate_names'] == [g['name'] for g in odd]
        assert seed['odd_candidate_bidegrees'] == [[g['d'], g['e']] for g in odd]
        proposals = {(row['d'], row['e']): row for row in seed['rows']}
        assert len(proposals) == len(seed['rows'])
    products = FiberProducts(source, args)
    unit = products.unit.reshape(1, -1)
    seeds = defaultdict(list)
    for index, g in enumerate(odd):
        seeds[g['d'], g['e']].append(index)
    zero = set(products.zero_candidates)
    points = sorted(((d, e) for d in range(args.max_total+1)
                     for e in range(args.max_total+1-d)
                     if 4*d+6*e+3 <= args.max_weight),
                    key=lambda point: (4*point[0]+6*point[1]+3, point[0]))
    new_points = [(d, e) for d, e in points if 4*d+6*e+3 > 58]
    result = {
        'schema': 'e14-odd-seven-direct-fiber-generation-v1',
        'field_prime': args.prime, 'prefix': 7,
        'max_weight': args.max_weight, 'max_total': args.max_total,
        'previously_certified_R_bound': 58,
        'input_binding': binding,
        'input_files': {name: hashlib.sha256(Path(path).read_bytes()).hexdigest()
                        for name, path in [('generators', args.generators), ('module', args.module)]},
        'even_candidate_words': [g['word'] for g in even],
        'even_candidate_bidegrees': [[g['d'], g['e']] for g in even],
        'odd_candidate_names': [g['name'] for g in odd],
        'odd_candidate_bidegrees': [[g['d'], g['e']] for g in odd],
        'QQ_algebras_certified': True, 'fibers': products.infos,
        'family_counts': {'a5': args.a5, 'b8': args.b8+getattr(args, 'extra_b8', 0),
                          'b7': args.b7},
        'family_base_counts': {name: getattr(args, name) for name in ['a5', 'b8', 'b7']},
        'extra_b8_appended_after_base_families': getattr(args, 'extra_b8', 0),
        'fiber_construction_workers': getattr(args, 'fiber_workers', 1),
        'seed': args.seed, 'b7_b0_samples': args.b7_b0_samples,
        'source_coordinate_dimension': products.width,
        'matrix_product_backend': ('exact-binary64-with-integer-bound' if args.exact_blas
                                   else 'numpy-int64'),
        'basis_proposals_from_previous_quotient': bool(proposal_path),
        'basis_seed_provenance_sha256': proposal_digest,
        'basis_proposals_are_trusted_inputs': False,
        'basis_proposals_method': 'actual words re-evaluated through current lower bases; actual minors recomputed',
        'fixed_family_low_image_recursion': True,
        'low_proposals_do_not_assume_spanning': True,
        'low_rows_are_actual_quotient_bases': False,
        'candidate_products': 'all 103 odd seeds plus all 153 even generators times lower images',
        'zero_even_candidate_images': [i for i in range(len(even)) if i in zero],
        'zero_odd_seed_images': [i for i in range(len(odd)) if len(even)+i in zero],
        'new_target_components': len(new_points),
        'new_target_dimension': sum(odd_seven_dimension(d, e) for d, e in new_points),
        'rows': [], 'complete': False, 'all_target_ranks_attained': False,
        'global_odd_generation_proved': False,
        'mathematical_dependencies': [
            'odd:finite-fiber-generation', 'odd:seven-compressed-generation',
            'known generation through58', 'M coefficient-degree generation bound28',
        ],
        'software': {'numpy': np.__version__, 'sympy': sp.__version__,
                     'python_flint': flint.__version__ if flint is not None else None},
    }
    bases, images = {}, {}
    # This auxiliary unit permits an odd seed to factor through the helper.
    # It is never inserted into the actual odd space in bidegree (0,0).
    helper_bases = {(0, 0): [()]}
    helper_images = {(0, 0): unit}
    last_save = time.monotonic()
    for d, e in points:
        tick = time.monotonic()
        weight = 4*d+6*e+3
        expected = odd_seven_dimension(d, e)
        echelon = DenseImageEchelon(products.width, args.prime, exact_blas=args.exact_blas)
        chosen_words, chosen_images = [], []
        seen = set()
        tested = 0

        def insert(words, values):
            nonlocal tested
            selected = echelon.insert_batch(values)
            tested += len(words)
            assert echelon.rank <= expected, (d, e, echelon.rank, expected)
            chosen_words.extend(words[i] for i in selected)
            chosen_images.extend(values[i].astype(np.uint16) for i in selected)

        proposal = proposals.get((d, e))
        proposed_count = len(proposal['basis_words']) if proposal else 0
        proposed_values = None
        proposed_words = []
        if proposal is not None and proposed_count <= expected:
            converted = encode_proposed_words(proposal['basis_words'], len(even), len(odd))
            if converted is not None:
                proposed_words, combined_words = converted
                proposed_values = proposed_word_images(
                    combined_words, d, e, source, helper_bases, helper_images, products)
        warm_minor = None
        if proposed_values is not None:
            proposed_pivots = proposal.get('minor_rows', [])
            # Low images must be completed by the current recursion, even
            # when all of the previously saved image words are independent.
            if (weight > 58 and proposed_count == expected
                    and len(proposed_pivots) == expected
                    and len(set(proposed_pivots)) == expected
                    and all(isinstance(i, int) and 0 <= i < products.width
                            for i in proposed_pivots)):
                determinant, independent = determinant_mod(
                    proposed_values[:, proposed_pivots], args.prime)
                if determinant:
                    warm_minor = {'minor_rows': list(proposed_pivots),
                                  'minor_determinant_mod_p': determinant,
                                  'minor_independently_recomputed': independent}
                    chosen_words = proposed_words
                    chosen_images = proposed_values
                    tested += proposed_count
            if warm_minor is None:
                for begin in range(0, proposed_count, args.batch_size):
                    insert(proposed_words[begin:begin+args.batch_size],
                           proposed_values[begin:begin+args.batch_size])
            seen.update(proposed_words)

        for index in seeds.get((d, e), []) if warm_minor is None else []:
            if echelon.rank == expected:
                break
            if len(even)+index in zero or (index, ()) in seen:
                continue
            insert([(index, ())], products.multiply(len(even)+index, unit))
            seen.add((index, ()))
        for index, g in enumerate(even if warm_minor is None else []):
            if echelon.rank == expected:
                break
            lower = d-g['d'], e-g['e']
            if index in zero or lower not in bases:
                continue
            words = bases[lower]
            pending_indices, pending_words = [], []
            for i, (oi, word) in enumerate(words):
                candidate = oi, tuple(sorted((index,)+word))
                if candidate in seen:
                    continue
                seen.add(candidate)
                pending_indices.append(i)
                pending_words.append(candidate)
                if len(pending_indices) == args.batch_size:
                    values = products.multiply(index, images[lower][pending_indices])
                    insert(pending_words, values)
                    pending_indices, pending_words = [], []
                    if echelon.rank == expected:
                        break
            if pending_indices and echelon.rank < expected:
                values = products.multiply(index, images[lower][pending_indices])
                insert(pending_words, values)
        rank = expected if warm_minor is not None else echelon.rank
        minor = warm_minor if warm_minor is not None else echelon.certify_minor(chosen_images)
        row = {
            'd': d, 'e': e, 'weight': weight,
            'quotient_dimension': expected, 'image_rank_mod_p': rank,
            'new_generation_test': weight > 58,
            'actual_quotient_basis_certified': weight > 58 and rank == expected,
            'basis_words': [{'odd': oi, 'even': list(word)} for oi, word in chosen_words],
            **minor, 'candidate_products_tested': tested,
            'basis_words_proposed': proposed_count,
            'basis_proposal_products_evaluated': 0 if proposed_values is None else proposed_count,
            'basis_adopted_after_proposed_minor_recomputation': warm_minor is not None,
            'all_candidate_products_exhausted': rank < expected,
            'seconds': time.monotonic()-tick,
        }
        result['rows'].append(row)
        print({key: row[key] for key in ['d', 'e', 'weight', 'quotient_dimension',
                                        'image_rank_mod_p', 'candidate_products_tested', 'seconds']}, flush=True)
        if weight > 58 and rank < expected:
            result['first_deficit'] = {
                'd': d, 'e': e, 'weight': weight, 'rank': rank, 'expected': expected,
                'interpretation': 'finite-model information loss or candidate insufficiency; undecided',
            }
            break
        bases[d, e] = chosen_words
        images[d, e] = (np.stack(chosen_images) if rank else
                         np.zeros((0, products.width), dtype=np.uint16))
        if (d, e) != (0, 0):
            helper_bases[d, e] = [word+(len(even)+oi,) for oi, word in chosen_words]
            helper_images[d, e] = images[d, e]
        if time.monotonic()-last_save >= args.checkpoint_seconds:
            result['seconds'] = time.monotonic()-started
            write_certificate(args.output, result)
            last_save = time.monotonic()
    new_rows = [row for row in result['rows'] if row['new_generation_test']]
    result['complete'] = len(result['rows']) == len(points) and 'first_deficit' not in result
    result['all_target_ranks_attained'] = result['complete']
    result['global_odd_generation_proved'] = (
        result['complete'] and args.max_weight == 135 and args.max_total >= 28
    )
    result['new_components_certified'] = sum(row['actual_quotient_basis_certified'] for row in new_rows)
    result['new_dimension_certified'] = sum(row['quotient_dimension'] for row in new_rows
                                           if row['actual_quotient_basis_certified'])
    result['low_image_dimension'] = sum(row['image_rank_mod_p'] for row in result['rows']
                                        if not row['new_generation_test'])
    result['seconds'] = time.monotonic()-started
    write_certificate(args.output, result)
    print({key: result.get(key) for key in ['complete', 'global_odd_generation_proved',
           'new_components_certified', 'new_dimension_certified', 'low_image_dimension',
           'first_deficit', 'seconds']}, flush=True)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--generators', required=True)
    parser.add_argument('--module', required=True)
    parser.add_argument('--output', required=True)
    parser.add_argument('--prime', type=int, default=32003)
    parser.add_argument('--max-weight', type=int, default=135)
    parser.add_argument('--max-total', type=int, default=28)
    parser.add_argument('--a5', type=int, default=64)
    parser.add_argument('--b8', type=int, default=64)
    parser.add_argument('--b7', type=int, default=3)
    parser.add_argument('--b7-b0-samples', type=int, default=6)
    parser.add_argument('--extra-b8', type=int, default=0,
                        help='append b8 models without changing the original family coordinates')
    parser.add_argument('--fiber-workers', type=int, default=1,
                        help='parallel workers only for independent QQ model construction')
    parser.add_argument('--basis-proposals',
                        help='untrusted odd-basis words to re-evaluate in the current family')
    parser.add_argument('--seed', type=int, default=783212)
    parser.add_argument('--batch-size', type=int, default=64)
    parser.add_argument('--checkpoint-seconds', type=int, default=60)
    parser.add_argument('--exact-blas', action='store_true',
                        help='use binary64 matrix products under the exact integer bound')
    run(parser.parse_args())
