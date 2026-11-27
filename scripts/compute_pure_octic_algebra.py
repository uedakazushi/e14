#!/usr/bin/env python3
"""All algebra relations for the 21 pure-octic even generators.

The manuscript bounds the full kernel by weight 120 using the P8 module
presentation. Modular ranks select complements to lower-degree relations;
QQ solves and original ZZ[b0,...,b7,c] identities certify the coefficients.
Minimality of the resulting algebra relations is not claimed.
"""
import argparse
import hashlib
import json
import resource
from collections import defaultdict
from functools import lru_cache
from math import gcd, lcm
from pathlib import Path
from time import monotonic

from flint import fmpq_mat, fmpz_mpoly_ctx, nmod_mat
from compute_boundary_module import derivative
from compute_even_module import generator_table_binding
from verify_parity_completion import even_bigraded_dimension


def pivots(matrix):
    rr, rank = matrix.rref()
    result, column = [], 0
    for row in range(rank):
        while not rr[row, column]:
            column += 1
        result.append(column)
        column += 1
    return result


def run(args):
    started = monotonic()
    source = json.loads(args.generators.read_text())
    module = json.loads(args.module.read_text())
    binding = generator_table_binding(source['generators'])
    assert binding == module['generator_table_binding']
    all_words = [w for row in module['algebra_indecomposable_rows'] for w in row['representatives']]
    assert len(all_words) == 153
    full_ctx = fmpz_mpoly_ctx.get(tuple('b'+str(i) for i in range(8))+('c',), 'lex')
    chart_ctx = fmpz_mpoly_ctx.get(tuple('b'+str(i) for i in range(7)), 'lex')
    full, chart, weights = {}, {}, {}
    for g in source['generators']:
        if any(any(m[:6]) for _, m in g['terms']):
            continue
        terms, reduced, dp = defaultdict(int), defaultdict(int), defaultdict(int)
        for coefficient, m in g['terms']:
            assert type(coefficient) is int and coefficient
            assert len(m) == 15 and all(type(x) is int and x >= 0 for x in m)
            assert sum(x*w for x, w in zip(m, [4]*6+[6]*8+[3])) == g['weight']
            assert sum(x*w for x, w in zip(m, list(range(-4, 2))+list(range(-6, 2))+[1])) == 0
            terms[tuple(m[6:])] += coefficient
            if not m[13]:
                reduced[tuple(m[6:13])] += coefficient
            for mon, scalar in derivative(m).items():
                dp[mon] += coefficient*scalar
        assert not any(dp.values())
        full[g['name']] = full_ctx.from_dict(dict(terms))
        chart[g['name']] = chart_ctx.from_dict(dict(reduced))
        weights[g['name']] = g['weight']
    indices = [j for j, w in enumerate(all_words) if all(n in full for n in w)]
    words = [all_words[j] for j in indices]
    assert len(words) == 21
    even_full, even_chart, degrees = [], [], []
    for word in words:
        f, c, weight = full_ctx.constant(1), chart_ctx.constant(1), 0
        for name in word:
            f *= full[name]
            c *= chart[name]
            weight += weights[name]
        assert weight % 6 == 0
        even_full.append(f)
        even_chart.append(c)
        degrees.append(weight//6)
    assert max(degrees) == 9

    @lru_cache(None)
    def monomials(e, start=0):
        if e == 0:
            return ((),)
        return tuple((j,)+tail for j in range(start, 21) if degrees[j] <= e
                     for tail in monomials(e-degrees[j], j))

    @lru_cache(maxsize=1024)
    def chart_word(word):
        return chart_ctx.constant(1) if not word else even_chart[word[0]]*chart_word(word[1:])

    @lru_cache(maxsize=256)
    def full_word(word):
        return full_ctx.constant(1) if not word else even_full[word[0]]*full_word(word[1:])

    result = {
        'schema': 'e14-pure-octic-algebra-v1', 'coefficient_field': 'QQ',
        'input_files': {k: hashlib.sha256(p.read_bytes()).hexdigest()
                        for k, p in [('generators', args.generators), ('module', args.module)]},
        'input_binding': binding, 'even_global_indices': indices, 'candidate_words': words,
        'generator_weights': [6*e for e in degrees], 'max_weight': args.max_weight,
        'theoretical_relation_bound': 120,
        'bound_input': 'P8 minimal module presentation: t0=66, t1=120; max S21 weight=54',
        'prime_for_selection_and_rank_certificates': args.prime,
        'relations': [], 'degree_checks': [], 'complete': False, 'minimality_claimed': False,
    }

    def save():
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(result, separators=(',', ':'))+'\n')

    for e in range(args.max_weight//6+1):
        block_start = monotonic()
        candidates = monomials(e)
        polynomials = [chart_word(w).to_dict() for w in candidates]
        coordinates = sorted(set().union(*(p.keys() for p in polynomials)))
        matrix = nmod_mat([[int(p.get(m, 0)) % args.prime for p in polynomials]
                          for m in coordinates], args.prime) if coordinates else None
        selected = pivots(matrix) if matrix is not None else []
        dimension = even_bigraded_dimension(0, e)
        assert len(selected) == dimension, (e, len(selected), dimension)
        selected_set = set(selected)
        dependent = [j for j in range(len(candidates)) if j not in selected_set]
        projection = {candidates[j]: i for i, j in enumerate(dependent)}
        old_rows = []
        if dependent:
            for relation in result['relations']:
                difference = e-relation['weight']//6
                if difference < 0:
                    continue
                for multiple in monomials(difference):
                    row = [0]*len(dependent)
                    for coefficient, word in relation['terms']:
                        position = projection.get(tuple(sorted(tuple(word)+multiple)))
                        if position is not None:
                            row[position] = (row[position]+coefficient) % args.prime
                    if any(row):
                        old_rows.append(row)
        old_pivots = pivots(nmod_mat(old_rows, args.prime)) if old_rows else []
        old_set = set(old_pivots)
        chosen_targets = [dependent[j] for j in range(len(dependent)) if j not in old_set]
        if chosen_targets:
            basis = [polynomials[i] for i in selected]
            selected_rows = pivots(nmod_mat(
                [[int(p.get(m, 0)) % args.prime for m in coordinates] for p in basis], args.prime))
            assert len(selected_rows) == dimension
            rows = [coordinates[j] for j in selected_rows]
            exact = fmpq_mat([[int(p.get(m, 0)) for p in basis] for m in rows])
            rhs = fmpq_mat([[int(polynomials[j].get(m, 0)) for j in chosen_targets] for m in rows])
            coefficients = exact.solve(rhs, algorithm='dixon')
            assert exact*coefficients == rhs
            for j, target in enumerate(chosen_targets):
                nonzero = [(coefficients[i, j], candidates[selected[i]])
                           for i in range(dimension) if coefficients[i, j]]
                denominator = lcm(*(int(c.denominator) for c, _ in nonzero))
                terms = [[denominator, list(candidates[target])]]
                terms += [[-int(c*denominator), list(word)] for c, word in nonzero]
                common = 0
                for coefficient, _ in terms:
                    common = gcd(common, abs(coefficient))
                terms = [[coefficient//common, word] for coefficient, word in terms]
                value = full_ctx.constant(0)
                for coefficient, word in terms:
                    value += coefficient*full_word(tuple(word))
                assert not value, (e, target)
                assert terms[0][0] % args.prime
                assert all(tuple(word) not in projection for _, word in terms[1:])
                result['relations'].append({'weight': 6*e, 'terms': terms})
        record = {'weight': 6*e, 'monomials': len(candidates), 'dimension_A': dimension,
                  'kernel_dimension': len(dependent), 'old_ideal_rank': len(old_pivots),
                  'added_relations': len(chosen_targets),
                  'seconds': round(monotonic()-block_start, 3)}
        assert record['old_ideal_rank']+record['added_relations'] == len(dependent)
        result['degree_checks'].append(record)
        print(record, flush=True)
        save()
    result['complete'] = args.max_weight == 120
    result['summary'] = {
        'relations': len(result['relations']),
        'terms': sum(len(r['terms']) for r in result['relations']),
        'maximum_relation_weight': max(r['weight'] for r in result['relations']),
        'seconds': round(monotonic()-started, 3),
        'peak_rss_mib': round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024, 1)}
    save()
    print(result['summary'], flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--generators', type=Path, required=True)
    parser.add_argument('--module', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--max-weight', type=int, default=120)
    parser.add_argument('--prime', type=int, default=32003)
    args = parser.parse_args()
    assert args.max_weight == 120 and args.prime == 32003
    run(args)

