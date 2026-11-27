#!/usr/bin/env python3
"""Index the entire determinant presentation or expand and verify a selected block over QQ.

--catalog counts the literal indices (including zero and redundant relations).
--block D S uses s = 2*sum(b exponents) + exponent(c). The optional JSON
contains the nonzero determinant columns up to a nonzero rational constant,
with primitive integer coefficients and the chosen generator names.
"""
import argparse
from collections import Counter
from functools import cache
from math import factorial, gcd, lcm, prod
from pathlib import Path
import json

from flint import fmpq_mat, fmpz_mat, fmpz_mpoly_ctx, nmod_mat

from compute_boundary_module import derivative
from compute_even_module import generator_table_binding
from verify_odd_products import read_json

ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / 'certificates/inputs/generators.json.gz'
BOUND = 168
CTX = fmpz_mpoly_ctx.get(tuple('a'+str(i) for i in range(6))
                         + tuple('b'+str(i) for i in range(8)) + ('c',), 'lex')
# The last coordinate counts d+s-ell. c contributes no deficit.
QUOTAS = [(1, 0, 5-i) for i in range(6)] + [(0, 2, 8-i) for i in range(8)]


def grade(m):
    return sum(m[:6]), 2*sum(m[6:14]) + m[14]


def weight(b):
    return 4*b[0] + 3*b[1]


def choices(j, d, s, deficit):
    a, b, h = QUOTAS[j]
    limit = min(d if a else s//2, deficit//h if h else d)
    for n in range(limit+1):
        yield n, (j+1, d-a*n, s-b*n, deficit-h*n)


@cache
def count(j, d, s, deficit):
    if j == len(QUOTAS):
        return int(d == deficit == 0)
    return sum(count(*rest) for _, rest in choices(j, d, s, deficit))


def exponents(j, d, s, deficit):
    if j == len(QUOTAS):
        if d == deficit == 0:
            yield (s,)
        return
    for n, rest in choices(j, d, s, deficit):
        if count(*rest):
            for suffix in exponents(*rest):
                yield (n,)+suffix


@cache
def coordinates(d, s, ell=0):
    return tuple(exponents(0, d, s, d+s-ell))


def inputs():
    doc = read_json(INPUT)
    records = doc['generators']
    binding = generator_table_binding(records)
    assert binding == doc['generator_table_binding'] and binding['count'] == 232
    forms = []
    for r in records:
        p = CTX.from_dict({tuple(m): c for c, m in r['terms']})
        degrees = {grade(m) for m in p.to_dict()}
        raw_degree, = degrees
        b = tuple(map(int, raw_degree))
        assert weight(b) == r['weight']
        forms.append((r['name'], b, p))
    return forms


def catalog(forms):
    multiplicities = Counter(b for _, b, _ in forms)
    sizes = Counter()
    for d in range(BOUND//4+1):
        for s in range((BOUND-4*d)//3+1):
            size = count(0, d, s, d+s)
            for b, copies in multiplicities.items():
                k = weight(b) + 4*d + 3*s
                if k <= BOUND:
                    sizes[k] += copies*size
    return {'bound': BOUND, 'indices_by_weight': dict(sorted(sizes.items())),
            'indices_including_zero_and_redundant': sum(sizes.values())}


def exact_kernel(p):
    """Use source rows chosen modulo a prime, then certify every null vector over ZZ."""
    reduced, rank = nmod_mat(p.transpose(), 32003).rref()
    positions = [next(j for j in range(reduced.ncols()) if reduced[i, j])
                 for i in range(rank)]
    rows = fmpz_mat(rank, p.ncols(), [p[i, j] for i in positions for j in range(p.ncols())])
    for sample in (rows, p):
        raw, nullity = sample.nullspace()
        cols = []
        for j in range(nullity):
            col = [int(raw[i, j]) for i in range(p.ncols())]
            divisor = gcd(*col)
            cols.append([x//divisor for x in col])
        kernel = fmpz_mat(p.ncols(), nullity, [c[i] for i in range(p.ncols()) for c in cols])
        if (p*kernel).is_zero():
            return kernel
    raise ArithmeticError('source kernel verification failed')


def block(forms, target, output):
    names, degrees, values = zip(*forms)

    @cache
    def words(d, s, start=0):
        if d == s == 0:
            return ((),)
        return tuple((i,)+tail for i in range(start, len(forms))
                     if degrees[i][0] <= d and degrees[i][1] <= s
                     for tail in words(d-degrees[i][0], s-degrees[i][1], i))

    @cache
    def image(w):
        return values[w[0]]*image(w[1:]) if w else CTX.constant(1)

    @cache
    def frames(d, s):
        basis, ws = coordinates(d, s), words(d, s)
        positions = {m: j for j, m in enumerate(basis)}
        p = fmpz_mat(len(basis), len(ws))
        v = fmpz_mat(len(basis), len(ws))
        for j, w in enumerate(ws):
            scale = factorial(len(w))//prod(factorial(n) for n in Counter(w).values())
            for m, c in image(w).to_dict().items():
                row = positions[m]
                p[row, j] = c
                v[row, j] = scale*c
        return p, v

    d, s = target
    ws, source = words(d, s), coordinates(d, s)
    cols = {w: i for i, w in enumerate(ws)}
    p, v = frames(d, s)
    kernel = exact_kernel(p)
    rank = len(ws)-kernel.ncols()
    # If W contains the word multinomial coefficients, the normalized
    # determinant discrepancy is orthogonal projection onto ker(p) for the
    # W^{-1} inner product. This evaluates the same bordered determinant
    # without a square matrix indexed by all source monomials.
    metric_kernel = fmpq_mat(kernel)
    for j, w in enumerate(ws):
        scale = factorial(len(w))//prod(factorial(n) for n in Counter(w).values())
        for t in range(kernel.ncols()):
            metric_kernel[j, t] /= scale
    dual = metric_kernel.transpose()
    if kernel.ncols():
        projector = fmpq_mat(kernel)*(dual*kernel).solve(dual)
    else:
        projector = fmpq_mat(len(ws), len(ws))
    assert fmpq_mat(p)*projector == fmpq_mat(len(source), len(ws))
    if 0 < len(source) <= 150:
        # Literal source determinant formula, independently of the small
        # word-space projector used for the expansion.
        next_rows = {m: j for j, m in enumerate(coordinates(d, s, 1))}
        deriv = fmpz_mat(len(next_rows), len(source))
        for j, m in enumerate(source):
            for t, c in derivative(m).items():
                deriv[next_rows[t], j] = c
        h = v*p.transpose() + deriv.transpose()*deriv
        identity = fmpq_mat(fmpz_mat([[int(i == j) for j in range(len(ws))]
                                      for i in range(len(ws))])) if ws else fmpq_mat(0, 0)
        assert projector == identity - v.transpose()*h.inv()*p

    spans = []
    relations = []
    nonzero = index_count = 0
    for i, (name, (a, b), _) in enumerate(forms):
        if a > d or b > s:
            continue
        low = (d-a, s-b)
        child_words = words(*low)
        size = len(coordinates(*low))
        index_count += size
        if not child_words:
            continue
        pp, vv = frames(*low)
        emb = fmpz_mat(len(ws), len(child_words))
        for j, w in enumerate(child_words):
            emb[cols[tuple(sorted((i,)+w))], j] = 1
        # p*emb consists of the original source products f_i*p_w.
        initial = emb*vv.transpose()
        r = projector*initial
        if size:
            spans.append(r)
        for j, m in enumerate(coordinates(*low)):
            if all(not r[t, j] for t in range(len(ws))):
                continue
            nonzero += 1
            if output:
                col = [r[t, j] for t in range(len(ws))]
                mult = lcm(*(int(c.denominator) for c in col))
                ints = [int(c*mult) for c in col]
                common = gcd(*ints)
                if next(a for a in ints if a) < 0:
                    common = -common
                relations.append({'factor': name, 'source_index': list(m),
                                  'terms': [[a//common, [names[t] for t in w]]
                                            for a, w in zip(ints, ws) if a]})
        # Independently include the full lower kernel by exact RREF on
        # ordinary commutative source words (no Gram matrices).
        lower = exact_kernel(pp)
        if lower.ncols():
            spans.append(emb*lower)
    # Rank of all columns using their Gram matrix after clearing denominators
    # per block. This avoids gluing a possibly very wide rational matrix.
    check = fmpz_mat(len(ws), len(ws))
    for mat in spans:
        integral, _ = fmpq_mat(mat).numer_denom()
        check += integral*integral.transpose()
    ideal_rank = check.rank()
    assert ideal_rank == len(ws)-rank
    summary = {'bidegree': target, 'weight': weight(target), 'source_rows': len(source),
               'presentation_monomials': len(ws), 'image_rank': rank, 'kernel_rank': ideal_rank,
               'formula_indices': index_count, 'nonzero_columns': nonzero}
    if output:
        output.write_text(json.dumps({'summary': summary, 'primitive_relations': relations},
                                     separators=(',', ':'))+'\n')
    return summary


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--catalog', action='store_true')
    mode.add_argument('--verify-through', type=int, metavar='WEIGHT')
    mode.add_argument('--block', type=int, nargs=2, metavar=('D', 'S'))
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    if args.output and not args.block:
        parser.error('--output writes the equations of a selected block')
    if args.block and (min(args.block) < 0 or weight(args.block) > BOUND):
        parser.error('require nonnegative D,S and 4D+3S <= 168')
    forms = inputs()
    if args.catalog:
        answer = catalog(forms)
    elif args.verify_through is not None:
        if not 1 <= args.verify_through <= BOUND:
            parser.error('require a weight from 1 to 168')
        kernel_by_weight = Counter()
        for d in range(args.verify_through//4+1):
            for s in range((args.verify_through-4*d)//3+1):
                if d or s:
                    row = block(forms, (d, s), None)
                    kernel_by_weight[row['weight']] += row['kernel_rank']
        answer = {'through_weight': args.verify_through, 'kernel_by_weight': kernel_by_weight,
                  'kernel_dimension_sum': sum(kernel_by_weight.values())}
    else:
        answer = block(forms, tuple(args.block), args.output)
    print(json.dumps(answer, sort_keys=True))
