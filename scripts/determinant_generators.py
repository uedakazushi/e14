#!/usr/bin/env python3
"""Index the determinant-character generators and expand a selected one over QQ."""
import argparse
from collections import Counter
import json

from flint import fmpq, fmpq_mat, fmpq_mpoly_ctx, fmpz_mat

from compute_boundary_module import derivative
from source_determinants import coordinates, count, grade, weight

CTX = fmpq_mpoly_ctx.get(tuple('a'+str(i) for i in range(6))
                         +tuple('b'+str(j) for j in range(9)), 'lex')
A, B = CTX.gens()[:6], CTX.gens()[6:]
ELL = tuple(range(-4, 2))+tuple(range(-6, 2))+(1,)


def act(poly, raising):
    result = CTX.constant(0)
    for offset, variables in [(0, A), (6, B)]:
        n = len(variables)-1
        if raising:
            for i in range(n):
                result += (i+1)*variables[i+1]*poly.derivative(offset+i)
        else:
            for i in range(1, n+1):
                result += (n-i+1)*variables[i-1]*poly.derivative(offset+i)
    return result


def project(exponents):
    if len(exponents) != 15 or min(exponents) < 0:
        raise ValueError('Expected 15 nonnegative source exponents')
    k = 87+weight(grade(exponents))
    if not 168 <= k <= 304 or sum(a*b for a, b in zip(ELL, exponents)) != 27:
        raise ValueError('Require source ell = 27 and determinant weight from 168 to 304')
    powers = exponents[:14]+(exponents[14]//2,)
    eps = exponents[14]%2
    h = 2*(27-eps)+3*sum(powers[:6])+4*sum(powers[6:])
    term = CTX.from_dict({powers: 1})
    result, denominator, r = term, 1, 0
    while (term := act(term, True)):
        r += 1
        denominator *= -r*(h+r+1)
        lowered = term
        for _ in range(r):
            lowered = act(lowered, False)
        result += lowered/denominator
    polynomial = {tuple(map(int, m[:14]))+(2*int(m[14])+eps,): c
                  for m, c in result.to_dict().items()}
    differential = Counter()
    for m, c in polynomial.items():
        for target, scale in derivative(m).items():
            differential[target] += scale*c
        assert weight(grade(m))+87 == k and sum(a*b for a, b in zip(ELL, m)) == 27
    assert not any(differential.values())
    return {'weight': k, 'terms_after_removing_eta':
            [[str(c), list(m)] for m, c in sorted(polynomial.items())]}


def catalog():
    by_weight = {}
    for k in range(168, 305):
        n = k-87
        size = 0
        for d in range(n//4+1):
            if (n-4*d)%3 == 0:
                s = (n-4*d)//3
                size += count(0, d, s, d+s-27)
        by_weight[k] = size
    return {'indices_by_weight': by_weight, 'indices_including_zero': sum(by_weight.values())}


def verify_through(maximum):
    if not 168 <= maximum <= 304:
        raise ValueError('Require a determinant weight from 168 to 304')
    columns = total_rank = 0
    for k in range(168, maximum+1):
        n = k-87
        for d in range(n//4+1):
            if (n-4*d)%3:
                continue
            s = (n-4*d)//3
            basis = coordinates(d, s, 27)
            if not basis:
                continue
            rows = {m: j for j, m in enumerate(basis)}
            targets = {m: j for j, m in enumerate(coordinates(d, s, 28))}
            deriv = fmpz_mat(len(targets), len(basis))
            projection = fmpq_mat(len(basis), len(basis))
            for j, m in enumerate(basis):
                for t, c in derivative(m).items():
                    deriv[targets[t], j] = c
                for c, t in project(m)['terms_after_removing_eta']:
                    projection[rows[tuple(t)], j] = fmpq(c)
            rank = projection.rank()
            assert projection*projection == projection
            assert rank == len(basis)-deriv.rank()
            columns += len(basis)
            total_rank += rank
    return {'through_weight': maximum, 'columns_verified': columns, 'rank_sum': total_rank}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument('--catalog', action='store_true')
    group.add_argument('--verify-through', type=int, metavar='WEIGHT')
    group.add_argument('--monomial', type=int, nargs=15,
                       help='exponents of a0,...,a5,b0,...,b7,c')
    args = parser.parse_args()
    try:
        if args.catalog:
            answer = catalog()
        elif args.verify_through is not None:
            answer = verify_through(args.verify_through)
        else:
            answer = project(tuple(args.monomial))
    except ValueError as exc:
        parser.error(str(exc))
    print(json.dumps(answer))
