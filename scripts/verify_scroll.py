#!/usr/bin/env python3
"""Exact identities for the eight-form determinantal subalgebra of E14.

The manuscript proves completeness of the ten relations by straightening.
Here we verify D-membership, the Jacobian, a Groebner basis of the stated
ideal, its weighted Hilbert series, and the three lowest minor syzygies.
The complete syzygy spaces in weights 43--46 are checked over QQ in the
polynomial ring on these eight forms, independently of the full ring R.
This does not compute a presentation of the whole automorphic ring.
"""

from itertools import combinations
import json

import sympy as sp
from sympy.polys.matrices import DomainMatrix


def main():
    a, b, c = sp.symbols('a0:6'), sp.symbols('b0:8'), sp.Symbol('c')
    H = 2*a[5]*b[4]-2*a[4]*b[5]+3*a[3]*b[6]-7*a[2]*b[7]+28*a[1]*c**2
    J = 3*a[3]**2-8*a[2]*a[4]+20*a[1]*a[5]
    K = -280*a[0]*c**2+35*a[1]*b[7]-10*a[2]*b[6]+5*a[3]*b[5]-4*a[4]*b[4]+5*a[5]*b[3]
    forms = [c*H, a[5]*H, c**2*J, c*a[5]*J, a[5]**2*J,
             c**2*K, c*a[5]*K, a[5]**2*K]
    weights = [13,14,14,15,16,16,17,18]
    source_weights = [4]*6+[6]*8+[3]
    source_ell = [i-4 for i in range(6)]+[j-6 for j in range(8)]+[1]
    for form, weight in zip(forms, weights):
        deriv = sum((i+1)*a[i+1]*sp.diff(form, a[i]) for i in range(5))
        deriv += sum((j+1)*b[j+1]*sp.diff(form, b[j]) for j in range(7))
        deriv += 8*c**2*sp.diff(form, b[7])
        assert sp.expand(deriv) == 0
        for mon in sp.Poly(form, *a, *b, c, domain=sp.QQ).as_dict():
            assert sum(e*w for e,w in zip(mon,source_weights)) == weight
            assert sum(e*w for e,w in zip(mon,source_ell)) == 0
    jacobian = sp.Matrix([J,H,K]).jacobian([a[1],b[4],b[3]]).det()
    assert sp.expand(jacobian-200*a[5]**3) == 0

    q = sp.symbols('U V W X Y C D1 E')
    U,V,W,X,Y,C,D1,E = q
    matrix = sp.Matrix([[U,W,X,C,D1],[V,X,Y,D1,E]])
    minors = {(i,j): sp.expand(matrix[:,[i,j]].det()) for i,j in combinations(range(5),2)}
    for minor in minors.values():
        assert sp.expand(minor.subs(dict(zip(q,forms)), simultaneous=True)) == 0
    # This positive monomial order has strictly decreasing row differences
    # 5,4,3,2,1 in the five columns, hence antidiagonal leading monomials.
    order_weights = [10,15,10,14,17,10,12,13]
    order = lambda mon: (sum(e*w for e,w in zip(mon,order_weights)), mon)
    groebner = sp.groebner(list(minors.values()), *q, order=order, domain=sp.QQ)
    assert len(groebner.polys) == 10
    expected = [V*W,V*X,V*C,V*D1,X**2,X*C,X*D1,Y*C,Y*D1,D1**2]
    expected_exponents = {sp.Poly(mon,*q).monoms()[0] for mon in expected}
    leading = {tuple(poly.LM(order=order).exponents) for poly in groebner.polys}
    assert leading == expected_exponents

    # Inclusion-exclusion for the leading monomial ideal gives an independent
    # exact weighted Hilbert series, without a freeness assumption.
    t = sp.Symbol('t')
    numerator = sp.Integer(0)
    leading = sorted(leading)
    for mask in range(1 << len(leading)):
        exponent = [0]*8
        for j, mon in enumerate(leading):
            if mask & (1 << j):
                exponent = [max(x,y) for x,y in zip(exponent,mon)]
        numerator += (-1)**mask.bit_count()*t**sum(e*w for e,w in zip(exponent,weights))
    hilbert = numerator/sp.prod(1-t**w for w in weights)
    expected_hilbert = (1+t**14+t**15+t**16+t**17)/sp.prod(1-t**w for w in [13,14,16,18])
    assert sp.cancel(hilbert-expected_hilbert) == 0
    r = minors
    syzygies = [X*r[0,1]-W*r[0,2]+U*r[1,2],
                Y*r[0,1]-X*r[0,2]+V*r[1,2],
                C*r[0,1]-W*r[0,3]+U*r[1,3]]
    assert all(sp.expand(p) == 0 for p in syzygies)
    # The largest multiplier weight is 46-28=18 < 2*13.  Thus every
    # possible coefficient is linear in the eight variables; the following
    # columns include the entire relation-module map in each stated weight.
    minor_weights = []
    for minor in minors.values():
        degrees = {sum(e*w for e,w in zip(mon,weights))
                   for mon in sp.Poly(minor,*q).monoms()}
        assert len(degrees) == 1
        minor_weights.append(degrees.pop())
    syzygy_spaces = []
    for weight, expected_dimension in zip(range(43,47),[1,2,3,4]):
        columns = [sp.Poly(variable*minor,*q,domain=sp.QQ).as_dict()
                   for minor, degree in zip(minors.values(),minor_weights)
                   for variable, variable_weight in zip(q,weights)
                   if degree+variable_weight == weight]
        monomials = sorted({mon for column in columns for mon in column})
        coefficient_matrix = sp.Matrix(len(monomials),len(columns),
                                       lambda i,j: columns[j].get(monomials[i],0))
        exact_matrix = DomainMatrix.from_Matrix(coefficient_matrix).convert_to(sp.QQ)
        rank = len(exact_matrix.rref(method='GJ')[1])
        dimension = len(columns)-rank
        assert dimension == expected_dimension, ('scroll syzygies',weight)
        syzygy_spaces.append({'weight':weight,'columns':len(columns),
                              'rank':rank,'dimension':dimension})
    print(json.dumps({'status':'PASS','field':'QQ','source_D_and_gradings':True,
                      'jacobian':'200*a5^3','generators':8,'relations':10,
                      'groebner_basis_size':len(groebner.polys),
                      'weighted_hilbert_identity':True,
                      'minor_syzygy_weights':[43,44,44],
                      'scroll_syzygy_spaces':syzygy_spaces,
                      'syzygy_scope':'eight-form subalgebra, not the full ring R'},indent=2))


if __name__ == '__main__':
    main()
