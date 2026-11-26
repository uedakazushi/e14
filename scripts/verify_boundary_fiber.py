#!/usr/bin/env python3
"""Exact check of the two-dimensional boundary specialization for E14.

The proof is in the manuscript: this script checks the chart identities,
explicit lifts of all 405 monomials, parity counts, and degree bounds.
It does not infer module generation from these lower bounds.
"""
import argparse
import json
from pathlib import Path
import sympy as sp


def verify():
    A, B, x, z, s2, s6, s10 = sp.symbols('A B x z s2 s6 s10')
    f = sp.Poly(A * (x - B)**5, x)
    g = sp.Poly((x - B)**8 + 8 * B * (x - B)**7, x)
    rho = {}
    for i in range(6):
        rho[16 - 3 * i] = f.nth(i)
    for j in range(7):
        rho[24 - 3 * j] = g.nth(j)
    assert g.nth(7) == 0 and g.nth(8) == 1
    assert [rho[w] for w in [1, 4, 6, 9]] == [A, -5*A*B, -28*B**2, 112*B**3]
    # The image of every T generator belongs to C[A, AB, B^2, B^3].
    for p in rho.values():
        for (i, j), coefficient in sp.Poly(p, A, B).terms():
            assert coefficient != 0 and (i, j) != (0, 1)
    # Identities before specialization, not merely evaluations on the surface.
    h12 = z**2*x**8 + 8*s2*x**7 + s6*x**6 + s10*x**5
    transformed = sp.Poly(sp.expand(z**6*h12.subs(x, x/z - s2/z**2)), x)
    assert sp.expand(transformed.nth(6) - (s6 - 28*s2**2/z**2)) == 0
    assert sp.expand(transformed.nth(5) - (112*s2**3/z**3 - 6*s6*s2/z + s10*z)) == 0
    X, Y, Z, W = sp.symbols('X Y Z W')
    substitution = {X: A, Y: A*B, Z: B**2, W: B**3}
    s_substitution = {X: 1/z, Y: s2/z**2,
                      Z: s2**2/z**2 - s6/28,
                      W: s2**3/z**3 - 3*s6*s2/(56*z) + s10*z/112}
    basis = []
    counts = {}
    for j in range(28):
        for i in range(28-j):
            if (i, j) == (0, 1):
                continue
            if j == 1:
                p = X**(i-1)*Y
                exponents = [i-1, 1, 0, 0]
            elif j % 2:
                p = X**i*Z**((j-3)//2)*W
                exponents = [i, 0, (j-3)//2, 1]
            else:
                p = X**i*Z**(j//2)
                exponents = [i, 0, j//2, 0]
            assert sp.expand(p.subs(substitution) - A**i*B**j) == 0
            # A product's pole is bounded by the sum of the four generator poles.
            pole_bound = sum(a*b for a, b in zip(exponents, [1, 2, 2, 3]))
            assert pole_bound == i+j <= 27
            weight = sum(a*b for a, b in zip(exponents, [1, 4, 6, 9]))
            assert weight == i+3*j
            basis.append({'i': i, 'j': j, 'weight': weight,
                          'XYZW_exponents': exponents, 'pole_bound': pole_bound})
            counts[weight] = counts.get(weight, 0)+1
    # Check each building block has the asserted pole bound globally on S.
    for variable, pole in zip([X, Y, Z, W], [1, 2, 2, 3]):
        assert sp.denom(sp.cancel(z**pole*s_substitution[variable])) == 1 or \
            sp.denom(sp.cancel(z**pole*s_substitution[variable])).is_Integer
    assert len(basis) == 405
    assert sum(v for k, v in counts.items() if k % 2 == 0) == 196
    assert sum(v for k, v in counts.items() if k % 2) == 209
    assert max(k for k in counts if k % 2 == 0) == 78
    assert max(k for k in counts if k % 2) == 81
    return {'status': 'PASS', 'field': 'QQ', 'boundary_order': 27,
            'image_dimension': 405, 'even_dimension': 196, 'odd_dimension': 209,
            'max_even_weight': 78, 'max_odd_weight': 81,
            'max_even_determinant_weight': 246, 'max_odd_determinant_weight': 249,
            'normalized_generators': {'X': 't1', 'Y': '-t4/5',
                                      'Z': '-t6/28', 'W': 't9/112'},
            'weight_dimensions': {str(k): counts.get(k, 0) for k in range(82)},
            'basis': basis,
            'scope': 'Symbolic checks supporting the proof and generator lower bounds; not a complete generating set.'}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, help='Optional exact monomial data; regenerable.')
    args = parser.parse_args()
    result = verify()
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({k: v for k, v in result.items()
                      if k not in {'basis', 'weight_dimensions'}}, indent=2))
