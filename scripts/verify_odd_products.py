#!/usr/bin/env python3
"""Replay an odd-product table as original-source integer identities.

This checker does not import the product producers, use their selected
minors or ranks, or evaluate on a chart or a finite model.  It derives the
expected unordered pairs from the supplied source table and caller's scope,
checks all indices and multidegrees, clears rational denominators, and
multiplies in ZZ[a0,...,a5,b0,...,b7,c] with FLINT.
"""

import argparse
import gzip
import hashlib
import json
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations_with_replacement
from math import lcm
from pathlib import Path
from time import monotonic

from flint import fmpz_mpoly_ctx


def read_json(path):
    payload = path.read_bytes()
    return json.loads(gzip.decompress(payload) if path.suffix == '.gz' else payload)


def verify(args):
    started = monotonic()
    source, module, certificate = (read_json(p) for p in
                                    (args.generators, args.module, args.certificate))
    assert certificate['schema'] == 'e14-exact-odd-products-v1'
    assert certificate['coefficient_field'] == 'QQ'
    assert certificate['complete'] is True
    for key, path in [('generators', args.generators), ('module', args.module)]:
        assert certificate['input_files'][key] == hashlib.sha256(path.read_bytes()).hexdigest()
    words = [w for row in module['algebra_indecomposable_rows'] for w in row['representatives']]
    assert len(words) == 153 and words == certificate['candidate_words']
    ctx = fmpz_mpoly_ctx.get(tuple('a'+str(i) for i in range(6))
                            +tuple('b'+str(i) for i in range(8))+('c',), 'lex')
    polynomials, gradings, canonical = {}, {}, []
    weights = [4]*6+[6]*8+[3]
    ells = list(range(-4, 2))+list(range(-6, 2))+[1]
    for g in source['generators']:
        name, weight = g['name'], g['weight']
        assert name not in polynomials
        terms, derivative, degrees = defaultdict(int), defaultdict(int), set()
        for coefficient, m in g['terms']:
            assert isinstance(coefficient, int) and coefficient
            assert len(m) == 15 and all(type(x) is int and x >= 0 for x in m)
            assert sum(w*x for w, x in zip(weights, m)) == weight
            assert sum(w*x for w, x in zip(ells, m)) == 0
            assert m[-1] % 2 == weight % 2
            degrees.add(sum(m[:6]))
            terms[tuple(m)] += coefficient
            for index in range(14):
                if index == 5 or m[index] == 0:
                    continue
                target = list(m)
                target[index] -= 1
                if index == 13:
                    target[14] += 2
                    scalar = 8
                else:
                    target[index+1] += 1
                    scalar = index+1 if index < 6 else index-5
                derivative[tuple(target)] += coefficient*m[index]*scalar
        assert len(degrees) == 1 and not any(derivative.values())
        terms = {m: c for m, c in terms.items() if c}
        polynomials[name] = ctx.from_dict(terms)
        gradings[name] = (weight, degrees.pop())
        canonical.append({'name': name, 'weight': weight,
                          'terms': [[list(m), [c, 1]] for m, c in sorted(terms.items())]})
    canonical.sort(key=lambda g: (g['name'], g['weight']))
    digest = hashlib.sha256(json.dumps(canonical, sort_keys=True, separators=(',', ':'),
                                       ensure_ascii=True).encode('ascii')).hexdigest()
    binding = {'schema': 'e14-exact-named-generators-v1', 'count': len(canonical), 'sha256': digest}
    assert binding == certificate['input_binding'] == module['generator_table_binding']
    assert len(polynomials) == 232
    even_polynomials, even_gradings = [], []
    for word in words:
        value, weight, d = ctx.constant(1), 0, 0
        assert word and all(name in polynomials for name in word)
        for name in word:
            value *= polynomials[name]
            weight += gradings[name][0]
            d += gradings[name][1]
        assert weight % 2 == 0 and (weight-4*d) % 6 == 0
        even_polynomials.append(value)
        even_gradings.append((weight, d, (weight-4*d)//6))
    odd = [g['name'] for g in source['generators'] if g['weight'] % 2
           and (not args.pure_octic or gradings[g['name']][1] == 0)]
    assert len(odd) == (15 if args.pure_octic else 103)
    expected = {tuple(sorted((a, b))) for a, b in combinations_with_replacement(odd, 2)
                if (gradings[a][0]+gradings[b][0] <= args.max_weight
                    or (args.include_pure_octic_through
                        and gradings[a][1] == gradings[b][1] == 0
                        and gradings[a][0]+gradings[b][0] <= args.include_pure_octic_through))}

    @lru_cache(None)
    def product(word):
        return ctx.constant(1) if not word else even_polynomials[word[0]]*product(word[1:])

    seen, total_terms = set(), 0
    for relation in certificate['relations']:
        pair = tuple(sorted(relation['pair']))
        assert len(pair) == 2 and pair in expected and pair not in seen
        seen.add(pair)
        weight = sum(gradings[name][0] for name in pair)
        d = sum(gradings[name][1] for name in pair)
        assert (weight-4*d) % 6 == 0
        e = (weight-4*d)//6
        assert (relation['weight'], relation['d'], relation['e']) == (weight, d, e)
        terms = []
        for text, word in relation['terms']:
            coefficient = Fraction(text)
            assert coefficient and all(type(i) is int and 0 <= i < 153 for i in word)
            assert tuple(sum(even_gradings[i][j] for i in word) for j in range(3)) == (weight, d, e)
            terms.append((coefficient, tuple(word)))
        assert terms
        denominator = lcm(*(c.denominator for c, _ in terms))
        actual = ctx.constant(0)
        for c, word in terms:
            actual += (c.numerator*(denominator//c.denominator))*product(word)
        assert actual == denominator*polynomials[pair[0]]*polynomials[pair[1]], pair
        total_terms += len(terms)
    assert seen == expected, {'missing': sorted(expected-seen), 'unexpected': sorted(seen-expected)}
    result = {'status': 'PASS', 'schema': 'e14-odd-product-independent-check-v1',
              'scope': 'pure-octic' if args.pure_octic else 'all odd pairs up to the stated weight',
              'max_weight': args.max_weight,
              'include_pure_octic_through': args.include_pure_octic_through,
              'pairs': len(seen), 'relation_terms': total_terms,
              'source_variables': 15, 'source_ring': 'ZZ[a0,...,a5,b0,...,b7,c]',
              'input_generator_derivatives_and_gradings_verified': True,
              'original_source_integer_identities_verified': True,
              'chart_or_quotient_coordinates_used': False,
              'producer_rank_or_solution_used': False,
              'all_5356_pairs_verified': len(seen) == 5356,
              'certificate_sha256': hashlib.sha256(args.certificate.read_bytes()).hexdigest(),
              'seconds': round(monotonic()-started, 3)}
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(result, indent=2)+'\n')
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--generators', type=Path, required=True)
    parser.add_argument('--module', type=Path, required=True)
    parser.add_argument('--certificate', type=Path, required=True)
    parser.add_argument('--max-weight', type=int, required=True)
    parser.add_argument('--pure-octic', action='store_true')
    parser.add_argument('--include-pure-octic-through', type=int, default=0,
                        help='Additionally check every pure-octic pair through this weight.')
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    assert 26 <= args.max_weight <= 102
    assert args.include_pure_octic_through == 0 or 42 <= args.include_pure_octic_through <= 102
    assert not (args.pure_octic and args.include_pure_octic_through)
    print(json.dumps(verify(args)), flush=True)
