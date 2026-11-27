#!/usr/bin/env python3
"""Exact small checks for the boundary models of the E14 coefficient ring.

The source columns and derivation come from verify_plucker.py.  This audit
checks polynomial identities, gradings, a five-variable scroll kernel,
and the explicit local quadratic equations.  The ring-theoretic arguments
(flat base change, normality, conductor and finite normalization) are in
the manuscript and are not replaced by bounded-degree computations here.

Run from the repository root: python scripts/verify_boundary_models.py
2026-11-27.
"""

import argparse
import json
from pathlib import Path

import sympy as sp

from verify_plucker import (construct_source, construct_extra_columns,
                            verify_global_normalization)
from verify_nullcone import transvectant


def check_grading(polynomial, source, weight, ell):
    weights = [4]*6+[6]*8+[3]
    ells = list(range(-4, 2))+list(range(-6, 2))+[1]
    monomials = sp.Poly(polynomial, *source).monoms()
    assert {sum(e*w for e, w in zip(m, weights)) for m in monomials} == {weight}
    assert {sum(e*h for e, h in zip(m, ells)) for m in monomials} == {ell}


def source_boundary_forms():
    a, b, c, q, v, deriv = construct_source()
    source = a+b+(c,)
    H = 28*a[1]*c**2-7*a[2]*b[7]+3*a[3]*b[6]-2*a[4]*b[5]+2*a[5]*b[4]
    qs = q+[560*c*H]
    vs = v+[-140*b[7]*H]

    def minor(i, j):
        return sp.expand(qs[i-1]*vs[j-1]-qs[j-1]*vs[i-1])

    D16 = (3*a[3]**2*a[4]**2-8*a[2]*a[4]**3-10*a[3]**3*a[5]
           +30*a[2]*a[3]*a[4]*a[5]-25*a[2]**2*a[5]**2)
    M14 = (c**2*(42*a[4]**2-35*a[3]*a[5])+25*a[5]**2*b[6]
           -35*a[4]*a[5]*b[7])
    r10 = 8*c**2*a[4]-5*a[5]*b[7]
    V14, W22, L26, T30 = a[5]*H, c**2*D16, D16*r10, D16*M14
    P = minor(1, 4)
    n = sp.expand(2*qs[0]**3-qs[3]**2)
    d40 = sp.expand(2*qs[0]**2*minor(1, 5)-qs[3]*minor(4, 5))
    Z54 = 30*(sp.cancel(P/c))**2*M14
    Y67 = qs[4]*Z54
    forms = {'H': (H, 10, -1), 'D16': (D16, 16, -2),
             'M14': (M14, 14, 2), 'r10': (r10, 10, 2),
             'V14': (V14, 14, 0), 'W22': (W22, 22, 0),
             'L26': (L26, 26, 0), 'T30': (T30, 30, 0)}
    for f, weight, ell in forms.values():
        assert deriv(f) == 0
        check_grading(f, source, weight, ell)
    assert sp.expand(n-25*a[5]**2*D16) == 0
    assert sp.expand(P-5*c*a[5]*D16) == 0
    assert sp.expand(sp.discriminant(D16, a[2])-8*qs[0]**3) == 0
    assert sp.gcd_list(sp.Poly(D16, a[2]).all_coeffs()) == 1
    identities = [2800*P*V14-qs[4]*n, n*W22-P**2,
                  2800*V14*W22-qs[4]*P, Z54-30*n*T30,
                  Y67-30*qs[4]*n*T30, d40-700*V14*L26,
                  qs[4]*n*L26-4*P*d40,
                  qs[4]*P*n-2800*P**2*V14,
                  qs[4]*P*n-70000*c**2*a[5]**3*H*D16**2]
    assert all(sp.expand(f) == 0 for f in identities)
    # This uses the already shared discriminant and injective-slice audit.
    # Together with Y67=30*q5*n*T30 it proves the S5 source relation.
    double_cover = verify_global_normalization(a, b, c, qs, {(1, 4): P}, deriv)
    assert double_cover['Y67_squared_equals_15_G134_via_injective_slice']
    assert double_cover['G134_nonzero_on_q5_divisor'] == 94080
    lam = sp.Symbol('lambda')
    family = dict.fromkeys(source, 0)
    family.update({c: 1, b[2]: lam})
    assert T30.subs(family) == 0
    assert all(f.subs(family) == 0 for f in qs)
    result = {
        'source_D_and_gradings': {name: [weight, ell] for name, (_, weight, ell) in forms.items()},
        'D16': str(D16), 'M14': str(M14),
        'boundary_definitions': {'V14': 'a5*H', 'W22': 'c^2*D16',
                                 'L26': 'D16*(8*c^2*a4-5*a5*b7)', 'T30': 'D16*M14'},
        'factorizations': {'n24': '25*a5^2*D16', 'p14': '5*c*a5*D16',
                           'h60': '70000*c^2*a5^3*H*D16^2=2800*p14^2*V14'},
        'D16_discriminant_in_a2': '8*q1^3', 'D16_primitive_in_a2': True,
        'source_relations': ['2800*P*V14=q5*n', 'n*W22=P^2', '2800*V14*W22=q5*P',
                             'Z54=30*n*T30', 'Y67=30*q5*n*T30',
                             'd40=700*V14*L26', 'q5*n*L26=4*P*d40'],
        'source_relation_count': len(identities),
        'reused_global_double_cover_audit': True,
        'T30_zero_on_nonfinite_family': True,
        'S5': {'generators': 29, 'relations': 71, 'maximum_generator_weight': 41,
               'additional_relation': '60*q5^2*n24^2*T30^2-G134=0',
               'proof_dependencies': 'The shared G134 irreducibility and S3 factoriality make the quadratic primitive; the degree-two field extension and Gauss lemma prove that it generates the full additional kernel.',
               'scope': 'A birational subring, strictly larger than S4; R is still not finite over S5.'}}
    context = dict(a=a, b=b, c=c, source=source, qs=qs, vs=vs, deriv=deriv,
                   H=H, D16=D16, M14=M14, V14=V14, W22=W22,
                   L26=L26, T30=T30, P=P, n=n, d40=d40, Z54=Z54)
    return result, context


def verify_scroll():
    V, A, B, W, t, X = sp.symbols('V A B W t X')
    relations = [A*W-B**2, B*V-A*t, V*W-B*t]
    variables = [V, A, B, W, t]
    basis = sp.groebner(relations, *variables, order='lex', domain=sp.QQ)
    expected = {(0, 1, 0, 1, 0), (1, 0, 1, 0, 0), (1, 0, 0, 1, 0)}
    assert len(basis.polys) == 3
    assert {tuple(f.LM(order='lex').exponents) for f in basis.polys} == expected
    elimination = sp.groebner([A-X**2*W, B-X*W, V-X*t],
                              X, *variables, order='lex', domain=sp.QQ)
    kernel = [f.as_expr() for f in elimination.polys if not f.as_expr().has(X)]
    assert len(kernel) == 3
    assert all(basis.reduce(f)[1] == 0 for f in kernel)
    kernel_basis = sp.groebner(kernel, *variables, order='lex', domain=sp.QQ)
    assert all(kernel_basis.reduce(f)[1] == 0 for f in relations)
    assert sp.expand(W*relations[1]-B*relations[2]+t*relations[0]) == 0
    assert sp.expand(A*relations[2]-V*relations[0]-B*relations[1]) == 0

    # On q5!=0 the base-changed ring has a nonregular height-one locus.
    x, y, s, u = sp.symbols('x y s u')
    chart_relations = [2*x**3-y**2-X**2*W, x*u-y*s-X*W]
    jacobian = sp.Matrix(chart_relations).jacobian([x, y, X, W, s, u])
    at_prime = jacobian.subs({x: 0, y: 0, X: 0})
    assert at_prime.rank() == 1
    assert all(f.subs({x: 0, y: 0, X: 0}) == 0 for f in chart_relations)
    return {
        'abstract_relations': list(map(str, relations)),
        'lex_order': ['V', 'A', 'B', 'W', 't'],
        'groebner_basis_size': 3, 'toric_elimination_kernel_verified': True,
        'toric_parametrization': {'A': 'X^2*W', 'B': 'X*W', 'V': 'X*t'},
        'base_change': {'A': 'n24', 'B': 'p14', 't': 'q5/2800'},
        'B14_22': {'generators': 30, 'relations': 73,
                   'complete_kernel_dependency': 'In S3 the three homogeneous elements q5,n24,p14 form a regular sequence; the manuscript proves freeness and flatness over their polynomial ring, so the toric injection survives base change.'},
        'nonnormal_height_one_locus': '(q1,q4,2800*V14/q5) on q5!=0',
        'generic_jacobian_rank_at_this_locus': 1,
        'normality_scope': 'The abstract scroll is normal, but B14_22 after base change is not.'}


def verify_L26_chart():
    x, y, P, q5, z, d, K37, q2, q3 = sp.symbols('q1 q4 P q5 Z54 d K37 q2 q3')
    n = 2*x**3-y**2
    assert sp.det(sp.Matrix([[y/P, -x/P], [2*x*x, -y]])) == n/P
    u1 = (y*P-x*d)/n
    u4 = (2*x*x*P-y*d)/n
    u2 = (K37-q2*d)/n
    assert sp.cancel(x*u4-y*u1-P) == 0
    assert sp.cancel(y*u4-2*x*x*u1-d) == 0
    F = (q3*n**4+70*u2*P*n**3-210*q2*d*P*n**2
         +2940*P**2*(4*x*d*d-4*u1*d*n+x*x*P*P))
    lam = q2*n*n+42*y*P*P
    Fchart = (23520*x*P*P*d*d-280*P*lam*d+q3*n**4
              +70*K37*P*n*n+2940*x*x*P**4)
    assert sp.cancel(F-Fchart) == 0
    L = sp.Symbol('L26')
    C108 = 15*q3*n**4+1050*K37*P*n*n+44100*x*x*P**4-z*z
    quadratic = 22050*x*n*n*L**2-1050*n*lam*L+C108
    assert sp.cancel(quadratic-(15*Fchart-z*z).subs(d, n*L/(4*P))) == 0
    theta = sp.Symbol('Theta58')
    monic = theta**2-lam*theta/21+x*C108/sp.Integer(22050)
    assert sp.expand(monic.subs(theta, x*n*L)-x*quadratic/sp.Integer(22050)) == 0
    # This point is a genuine Pluecker point in the P big cell.  Both
    # complete local relations specialize to zero, leaving C[L26].
    point = {x: 0, y: 1, P: 1, q5: 0, q2: -42, q3: 0, K37: 0, z: 0}
    assert quadratic.subs(point) == 0
    d40 = sp.Symbol('d40')
    assert (q5*n*L-4*P*d40).subs(point).subs(d40, 0) == 0
    return {
        'P_big_cell_coordinate_determinant': 'n24/p14',
        'F108_rewritten': str(Fchart),
        'linear_relation': 'q5*n24*L26-4*p14*d40=0',
        'quadratic_relation': '22050*q1*n24^2*L26^2-1050*n24*(q2*n24^2+42*q4*p14^2)*L26+15*q3*n24^4+1050*K37*p14*n24^2+44100*q1^2*p14^4-Z54^2=0',
        'K37': '2*q1^2*p12+q4*p24',
        'Theta58': 'q1*n24*L26=4*q1*p14*d40/q5',
        'Theta58_monic_relation': 'Theta58^2-lambda58*Theta58/21+q1*C108/22050=0',
        'local_presentation': 'R[p14^-1]=S4[(p14*n24)^-1][L26], with the two displayed relations',
        'finite_normalization_open': 'q1*p14*n24 != 0',
        'conductor_on_finite_open': '(q5,d40)*S4=q5*R',
        'nonfinite_fiber_without_q1': {'P': 1, 'n24': -1, 'q1': 0, 'q4': 1,
                                     'q2': -42, 'q3': 0, 'q5': 0,
                                     'd40': 0, 'K37': 0, 'Z54': 0,
                                     'fiber_ring': 'C[L26]'},
        'scope': 'The script checks the equations and fiber specialization; the complete presentation, regularity and conductor arguments are proved in the manuscript.'}


def verify_polynomial_fibers(context):
    """Lift both nonfinite fibers to complete polynomial source families."""
    a, b, c = context['a'], context['b'], context['c']
    extra_q, extra_v, _ = construct_extra_columns(a, b, c)
    qs, vs = context['qs']+extra_q, context['vs']+extra_v
    t = sp.Symbol('t')
    family = {a[5]: -sp.Rational(1, 5), a[4]: t/2, a[3]: -t*t/2,
              a[2]: 1+t**3/4, b[6]: -7*t*t, c: 1, b[7]: 0}
    qval = [0, -42, 0, 1, 0, 0, 0]
    vval = [-1, -42*t, 0, t, 0, 0, 0]
    family[b[5]] = sp.expand((qval[1]+56*family[a[2]]
                              +12*family[a[4]]*family[b[6]])/(10*family[a[5]]))
    family[b[4]] = sp.expand((qval[2]-60*family[b[6]]**2)/224)
    family[b[3]] = sp.expand((-vval[2]-20*family[b[5]]*family[b[6]])/280)
    family[a[1]] = sp.expand((qval[4]/sp.Integer(560)-3*family[a[3]]*family[b[6]]
                              +2*family[a[4]]*family[b[5]]
                              -2*family[a[5]]*family[b[4]])/28)
    family[a[0]] = sp.expand((5*family[a[5]]*family[b[3]]-4*family[a[4]]*family[b[4]]
                              +5*family[a[3]]*family[b[5]]-10*family[a[2]]*family[b[6]]
                              -qval[5]/(4*family[a[5]]))/280)
    family[b[2]] = sp.expand((5*family[b[5]]**2-12*family[b[4]]*family[b[6]]
                              -vval[5]/family[a[5]]**2)/56)
    family[b[1]] = sp.expand((qval[6]/sp.Integer(4)+8*family[b[4]]*family[b[5]]
                              -36*family[b[3]]*family[b[6]])/784)
    family[b[0]] = sp.expand((vval[6]-6*family[b[6]]**4
                              -112*family[b[5]]**2*family[b[6]]
                              +224*family[b[4]]*family[b[6]]**2)/175616)
    assert set(family) == set(context['source'])
    assert all(sp.Poly(f, t).domain.is_QQ or sp.Poly(f, t).domain.is_ZZ
               for f in family.values())
    assert all(sp.expand(f.subs(family)-expected) == 0 for f, expected in zip(qs, qval))
    assert all(sp.expand(f.subs(family)-expected) == 0 for f, expected in zip(vs, vval))
    minor_values = {(0, j+1): sp.Integer(qval[j]) for j in range(7)}
    minor_values.update({(i+1, j+1): sp.expand(qval[i]*vval[j]-qval[j]*vval[i])
                         for i in range(7) for j in range(i+1, 7)})
    assert len(minor_values) == 28
    assert all(not f.has(t) for f in minor_values.values())
    assert sp.expand(context['Z54'].subs(family)) == 0
    assert sp.expand(context['L26'].subs(family)+4*t) == 0
    assert sp.expand(context['P'].subs(family)) == 1
    assert sp.expand(context['n'].subs(family)) == -1

    # At the vertex of S5 the pure-octavic form P18 still records a full
    # affine line.  The old coefficient formula is checked again here.
    lam = sp.Symbol('lambda')
    vertex_family = dict.fromkeys(context['source'], 0)
    vertex_family.update({c: 1, b[2]: lam})
    assert all(f.subs(vertex_family) == 0 for f in qs)
    assert context['T30'].subs(vertex_family) == 0
    P18 = (30*b[6]**3-105*b[5]*b[6]*b[7]+70*b[5]**2*c**2
           +147*b[4]*b[7]**2-588*b[3]*b[7]*c**2+1568*b[2]*c**4)
    assert context['deriv'](P18) == 0
    check_grading(P18, context['source'], 18, 0)
    assert P18.subs(vertex_family) == 1568*lam
    return {
        'P_nonzero_fiber': {
            'source_family': {str(k): str(v) for k, v in family.items()},
            'all_28_minors_constant': True,
            'minor_values': {str(k): str(v) for k, v in minor_values.items()},
            'P_n_q1_Z54_L26': ['1', '-1', '0', '0', '-4*t'],
            'fiber_ring': 'C[L26]',
            'conclusion': 'R[p14^-1] is not finite over S4[(p14*n24)^-1].'},
        'vertex_fiber': {
            'source_family': 'f=0, g=x^8+lambda*x^2, c=1',
            'all_28_minors_and_T30_zero': True,
            'P18_restriction': '1568*lambda',
            'conclusion': 'R is not finite over S5.'}}


def verify_finite_base(context):
    a, b, c = context['a'], context['b'], context['c']
    x, y = sp.symbols('x y')
    f = sum(a[i]*x**i*y**(5-i) for i in range(6))
    g = sum(b[j]*x**j*y**(8-j) for j in range(8))+c**2*x**8
    J14 = sp.expand(transvectant(f*f, g, 4, x, y).subs({x: 1, y: 0}))
    E14 = (10*a[5]**2*b[4]-10*a[4]*a[5]*b[5]+4*a[4]**2*b[6]
           +5*a[3]*a[5]*b[6]-7*a[3]*a[4]*b[7]+7*a[3]**2*c**2)
    W14 = c**2*(3*a[3]**2-8*a[2]*a[4]+20*a[1]*a[5])
    assert sp.expand(J14-10080*(E14+context['V14']-W14)) == 0
    q2, q3, q5, u2, B = sp.symbols('q2 q3 q5 u2 B')
    alpha = sp.Rational(30, 7)*a[5]
    beta = sp.Rational(72, 5)*a[4]**2/a[5]-12*a[3]
    gamma = sp.Rational(6, 5)*a[4]*(q2+56*a[2])/a[5]-a[5]*q3/14-u2
    quadratic = sp.Poly(alpha*B**2+beta*B+gamma, B)
    sub = {c: 1, b[7]: 0, b[6]: B,
           b[5]: (q2+56*a[2]+12*a[4]*B)/(10*a[5]),
           b[4]: (q3-60*B**2)/224}
    sub[a[1]] = sp.expand((q5/560-3*a[3]*B+2*a[4]*sub[b[5]]
                           -2*a[5]*sub[b[4]])/28)
    q1 = context['qs'][0]
    s0 = (3*a[3]**2-6*a[2]*a[4]+a[4]*q2/28+a[5]*q5/784+5*a[5]*u2/56)
    residual = W14.subs(sub, simultaneous=True)-3*q1*B/14-s0
    assert sp.rem(sp.Poly(residual, B), quadratic).is_zero
    rho = 10080*(4*a[3]**2-8*a[2]*a[4]-2*a[4]*q2/7
                 -5*a[5]*u2/7+a[5]*q5/1960)
    residual = J14.subs(sub, simultaneous=True)-2880*q1*B-rho
    assert sp.rem(sp.Poly(residual, B), quadratic).is_zero
    return {
        'source_J14_identity': 'J14=10080*(E14+V14-W14)',
        'W14_source': str(W14), 'J14_quadratic_basis_B_coefficient': '2880*q1',
        'rho': str(rho), 'generator_count_upper_bound': 47,
        'maximum_generator_weight': 42,
        'finite_birational_base': 'Bfin=S3[the original 23 nullcone forms]',
        'normalization': 'R',
        'scope': 'The identities prove fraction-field equality. Finiteness uses the proved nullcone lemma and R finite over its even part. The global relation ideal of Bfin is not computed.'}



def verify_P_chart(context):
    """Full P-chart, one finite quadratic normalization, and its conductors.

    The source identities are exact in all fifteen original variables.
    The free module decompositions and full ideals are proved in the paper;
    this function verifies their polynomial coordinate transformations.
    """
    a, b, c = context['a'], context['b'], context['c']
    q, v = context['qs'], context['vs']
    source_P, source_n = context['P'], context['n']
    source_Xi = 30*q[0]*context['T30']-105*q[3]*context['L26']
    source_Upsilon = 30*q[3]*context['T30']-210*q[0]**2*context['L26']
    for f, weight in [(source_Xi, 38), (source_Upsilon, 42)]:
        assert context['deriv'](f) == 0
        check_grading(f, context['source'], weight, 0)
    Q4 = (a[5]**3*a[1]-sp.Rational(2, 5)*a[5]**2*a[2]*a[4]
          +sp.Rational(3, 25)*a[5]*a[3]*a[4]**2-sp.Rational(3, 125)*a[4]**4)
    p12 = q[0]*v[1]-q[1]*v[0]
    p24 = q[1]*v[3]-q[3]*v[1]
    source_K37 = 2*q[0]**2*p12+q[3]*p24
    assert sp.expand(1960000*source_P**3*Q4-
                     (70*source_K37*source_n**2+q[4]*source_n**3
                      -5880*source_P**3*q[0]**2
                      +28*source_P*source_n*source_Xi)) == 0
    assert sp.expand(q[0]*q[4]*source_Upsilon-q[4]*q[3]*source_Xi
                     +420*source_P*context['d40']) == 0
    assert sp.expand(context['Z54']-2*q[0]**2*source_Xi
                     +q[3]*source_Upsilon) == 0
    u, w = sp.symbols('u w')
    f = sum(a[i]*u**i*w**(5-i) for i in range(6))
    g = sum(b[i]*u**i*w**(8-i) for i in range(8))+c**2*u**8
    J14 = sp.expand(transvectant(f*f, g, 4, u, w).subs({u: 1, w: 0}))
    assert sp.expand(5*source_P*source_n**2*J14-33600000*source_P**3*Q4
                     +8400*source_K37*source_n**2+12*q[4]*source_n**3
                     -201600*q[0]**2*source_P**3) == 0

    x, y, P, d, Z, q2, q3, q5, K, xi, eta, W = sp.symbols(
        'q1 q4 P d Z54 q2 q3 q5 K37 Xi38 Upsilon42 W63')
    n = 2*x**3-y**2
    lam = q2*n**2+42*y*P**2
    C108 = 15*q3*n**4+1050*K*P*n**2+44100*x**2*P**4
    F = 23520*x*P**2*d**2-280*P*lam*d+C108/15
    xi_expr = (x*Z-420*P*y*d)/n
    eta_expr = (y*Z-840*P*x**2*d)/n
    assert sp.cancel((y*xi_expr-x*eta_expr)/(420*P)-d) == 0
    assert sp.cancel(2*x**2*xi_expr-y*eta_expr-Z) == 0
    alpha = 10*x*lam/n
    beta = -2*x*xi**2-10*y*lam*xi/n+C108/n
    quadratic = eta**2+alpha*eta+beta
    assert sp.cancel(quadratic.subs({xi: xi_expr, eta: eta_expr})
                     +(Z**2-15*F)/n) == 0
    assert sp.diff(quadratic, q3) == 15*n**3
    base_quadratic = W**2+alpha*x*q5*W+beta*(x*q5)**2
    assert sp.expand(base_quadratic.subs(W, x*q5*eta)
                     -(x*q5)**2*quadratic) == 0
    assert sp.cancel(2*x**2/n*(x*q5)-y*q5/n*y-q5) == 0
    return {
        'source_forms': {'Xi38': '30*q1*T30-105*q4*L26',
                         'Upsilon42': '30*q4*T30-210*q1^2*L26'},
        'source_D_ell_and_weights': [[38, 0], [42, 0]],
        'Q4_identity': '1960000*P^3*Q4=70*K37*n^2+q5*n^3-5880*P^3*q1^2+28*P*n*Xi38',
        'J14_identity': 'J14=96*Xi38/n+20160*q1^2*P^2/n^2-1440*K37/P+36*n*q5/(35*P)',
        'inverse_coordinates': ['d=(q4*Xi38-q1*Upsilon42)/(420*P)',
                                'Z54=2*q1^2*Xi38-q4*Upsilon42'],
        'lambda58': 'q2*n^2+42*q4*P^2',
        'C108': '15*q3*n^4+1050*K37*P*n^2+44100*q1^2*P^4',
        'monic_quadratic': 'Upsilon42^2+10*q1*(lambda58/n)*Upsilon42-2*q1*Xi38^2-10*q4*(lambda58/n)*Xi38+C108/n=0',
        'coefficient_of_q3': '15*n^3',
        'base_D': 'C[P^+-1,q1,q4,n^-1,q2,K37,q3,K39,q6,K44,q7,K48,q5,Xi38]',
        'full_chart': 'R[P^-1]=D direct_sum D*Upsilon42',
        'finite_birational_base': 'BQ=S3[(P*n)^-1][Q4]=S3[(P*n)^-1][J14]=D direct_sum (q1*q5)*D*Upsilon42',
        'base_hypersurface': 'D[W63]/(W63^2+alpha*q1*q5*W63+beta*(q1*q5)^2), W63=q5*q4*Xi38-420*P*d40',
        'conductor': '(q1*q5)*R[P^-1]=(q1*q5,q5*q4*Xi38-420*P*d40)*BQ',
        'with_Z54': 'BQ[Z54]=D direct_sum (q4,q5)*D*Upsilon42; conductor=(q4,q5)*R[P^-1]',
        'finite_base_comparison': 'For the finite bases containing Q4, n is already invertible on P!=0. Writing each added form A_i+B_i*Upsilon42 gives D direct_sum I*Upsilon42 with I=(q1*q5,B_i); its conductor is I*R[P^-1].',
        'scope': 'Complete local presentations and conductor proofs are in the manuscript. The four-form certificate below proves equality of both finite bases with R on P!=0.'}


def verify_P_chart_four_forms():
    """Direct unit-ideal certificate and explicit four-form generation on P!=0."""
    x,y,P,n,q2,q5,K,K39,q6,xi,eta=sp.symbols('q1 q4 P n q2 q5 K37 K39 q6 Xi38 Upsilon42')
    z=5*P/n
    A3=-x/5;A2=y/25
    A1=(70*K*n**2+q5*n**3-5880*P**3*x*x+28*P*n*xi)/(1960000*P**3)
    H=q5/(560*z)
    b7=(x*eta-y*xi)/(21*n*n)
    b6=-sp.Rational(5,6)/x*(K/(2*z*n)+21*A2*b7+4*H-112*A1*z*z)
    b5=(q2+56*A2*z*z-21*A3*b7)/10
    b4=(H-28*A1*z*z+7*A2*b7-3*A3*b6)/2
    b3=(-K39/(4*z*n)+21*b4*b7-5*b5*b6)/(70*z*z)
    A0=(5*b3+5*A3*b5-10*A2*b6+35*A1*b7-q6/(4*z))/(280*z*z)
    # Q5=A0 on the normalized S-slice a5=1,a4=0.
    J18=(43243200*b3+12355200*A3*b5-5702400*A2*b6
         +3326400*(A1+A3*A3)*b7-2419200*(A0+2*A2*A3)*z*z)
    g211=2*b3*z*z+2*b4*b7+2*b5*b6
    g213=2*b5*z*z+2*b6*b7
    g214=2*b6*z*z+b7*b7
    g215=2*b7*z*z
    g216=z**4
    M16=14400*g211+112320*A3*g213-524160*A2*g214+3931200*A1*g215-62899200*A0*g216
    alpha=10*x*(q2*n*n+42*y*P*P)/n

    def slope(f):
     p=sp.Poly(sp.expand(f),eta)
     assert p.degree()<=2
     return sp.expand(p.nth(1)-alpha*p.nth(2))

    def reduce_n(f):
     num,den=sp.fraction(sp.together(f))
     assert den.free_symbols <= {P,x,n}
     assert len(sp.Poly(den,P,x,n).terms())==1
     rem=sp.rem(sp.Poly(sp.expand(num),n),sp.Poly(n-2*x**3+y*y,n)).as_expr()
     return sp.factor(rem),sp.factor(den)

    def zero_mod_n(f):
     rem,_=reduce_n(f)
     assert rem==0,rem

    bQ5=slope(A0);bJ18=slope(J18);bM16=slope(M16)
    F5=(x*K*n*n+2*P*n*n*q2*y+x*n**3*q5/28+sp.Rational(6,5)*P*x*n*xi
        +252*P**3*x**3-672*P**3*n)
    F18=(-sp.Rational(59,2)*x*K*n*n+40*P*n*n*q2*y+x*n**3*q5/140
         +sp.Rational(21,5)*P*x*n*xi+882*P**3*x**3-2968*P**3*n)
    zero_mod_n(294000000*P**5*bQ5-F5)
    zero_mod_n(sp.Rational(7,72)*P**3*n*n*bJ18-F18)
    FM=5*x*K*n*n-2*P*x*n*xi-10*P*n*n*q2*y-420*P**3*x**3+1680*P**3*n
    zero_mod_n(sp.Rational(35,1248)*P*n**4*bM16-FM)
    assert sp.expand(FM+sp.Rational(95,99)*F5+sp.Rational(20,99)*F18-n**3*x*q5/28-sp.Rational(43120,99)*P**3*n)==0

    # At x=0, n=-y^2 is a unit; hence the coefficient ideal plus (x) is all D.
    assert sp.expand((F18-20*F5).subs(x,0).subs(n,-y*y)+10472*P**3*y*y)==0
    Hstar=sp.Rational(99,2)*K*n*n+sp.Rational(99,140)*n**3*q5+sp.Rational(99,5)*P*n*xi+4158*P**3*x*x
    assert sp.expand(F18-20*F5+x*Hstar-10472*P**3*n)==0
    # In the quotient by the coefficient ideal x is now a unit, and x*q5=0
    # forces q5=0. The remaining two linear equations solve K37 and Xi38.
    K_star=P*q2*y/x-sp.Rational(616,33)*P**3/(x*n)
    xi_star=-sp.Rational(5,2)*n*q2*y/x-210*P**2*x*x/n+sp.Rational(56980,99)*P**2/x
    special={q5:0,K:K_star,xi:xi_star}
    assert sp.cancel(F5.subs(special,simultaneous=True))==0
    assert sp.cancel(F18.subs(special,simultaneous=True))==0
    matrix=sp.Matrix([[sp.diff(F5,K),sp.diff(F5,xi)],[sp.diff(F18,K),sp.diff(F18,xi)]])
    assert sp.factor(matrix.det())==sp.Rational(198,5)*P*x*x*n**3
    # The third coefficient becomes a unit: the decisive identity.
    zero_mod_n(bM16.subs(special,simultaneous=True)-sp.Rational(46592,3)*P**2/n**3)
    # Give a second short calculation after specialization directly in source
    # S-coordinates, without using the general M16 coefficient above.
    A1_star=sp.Rational(17,2250)*n/x-sp.Rational(3,500)*x*x
    assert sp.cancel(A1.subs(special,simultaneous=True)-A1_star)==0

    # Check the short source expressions independently against the defining
    # transvectants, before substituting the rational S-slice coordinates.
    f0,f1,f2,f3,cS,g3,g4,g5,g6,g7,u,w=sp.symbols('f0 f1 f2 f3 cS g3 g4 g5 g6 g7 u w')
    fS=u**5+f3*u**3*w**2+f2*u**2*w**3+f1*u*w**4+f0*w**5
    gS=cS**2*u**8+g7*u**7*w+g6*u**6*w**2+g5*u**5*w**3+g4*u**4*w**4+g3*u**3*w**5
    jshort=(43243200*g3+12355200*f3*g5-5702400*f2*g6
            +3326400*(f1+f3**2)*g7-2419200*(f0+2*f2*f3)*cS**2)
    mshort=(14400*(2*g3*cS**2+2*g4*g7+2*g5*g6)
            +112320*f3*(2*g5*cS**2+2*g6*g7)
            -524160*f2*(2*g6*cS**2+g7**2)+3931200*f1*(2*g7*cS**2)
            -62899200*f0*cS**4)
    assert sp.expand(transvectant(fS**3,gS,5,u,w).subs({u:1,w:0})-jshort)==0
    assert sp.expand(transvectant(fS,gS**2,5,u,w).subs({u:1,w:0})-mshort)==0
    # An explicit identity recovers Upsilon42 using Q5,J18,M16 alone after
    # inverting P*n. All its displayed terms are global source polynomials.
    q3=sp.Symbol('q3')
    lam=q2*n**2+42*y*P**2
    beta=-2*x*xi**2-10*y*lam*xi/n+15*q3*n**3+1050*K*P*n+44100*x**2*P**4/n
    d40=q5*(y*xi-x*eta)/(420*P)
    recovery=(sp.Rational(35,1248)*P*n**4*M16
              +sp.Rational(9310000000,33)*P**5*A0
              +sp.Rational(35,1782)*P**3*n**2*J18
              +15*P*n**3*d40+sp.Rational(105,13)*n**4*K39
              -sp.Rational(4508000,33)*P**5*x*y
              -sp.Rational(11200,3)*P**3*n**2*x*q2
              -sp.Rational(17605,3)*P**2*n**3*q6
              -sp.Rational(43120,99)*P**3*n*eta)
    recovery_poly=sp.Poly(sp.expand(recovery),eta)
    assert recovery_poly.degree()<=2
    zero_mod_n(recovery_poly.nth(1)-alpha*recovery_poly.nth(2))
    zero_mod_n(recovery_poly.nth(0)-beta*recovery_poly.nth(2))
    return {
        'status':'PASS',
        'source_short_transvectants_verified':True,
        'source_slice':'a5=1,a4=0,c=5P/n,a3=-q1/5,a2=q4/25,a1=Q4',
        'coefficient_ideal':'I=(q1*q5,b_Q5,b_J18,b_M16)',
        'F5':str(F5),'F18':str(F18),'FM':str(FM),
        'slopes':{'Q5':'F5/(294000000*P^5)',
                  'J18':'72*F18/(7*P^3*n^2)',
                  'M16':'1248*FM/(35*P*n^4)'},
        'direct_unit_certificate':'FM+(95/99)*F5+(20/99)*F18-(n^3/28)*q1*q5=(43120/99)*P^3*n',
        'independent_elimination_check':{
            'q1_unit_certificate':'F18-20*F5+q1*Hstar=10472*P^3*n',
            'Hstar':str(Hstar),'linear_determinant':'198*P*q1^2*n^3/5',
            'K37':str(K_star),'Xi38':str(xi_star),
            'last_unit_slope':'46592*P^2/(3*n^3)'},
        'explicit_Upsilon42_recovery':'(43120/99)*P^3*n*Upsilon42=(35/1248)*P*n^4*M16+(9310000000/33)*P^5*Q5+(35/1782)*P^3*n^2*J18+15*P*n^3*d40+(105/13)*n^4*K39-(4508000/33)*P^5*q1*q4-(11200/3)*P^3*n^2*q1*q2-(17605/3)*P^2*n^3*q6',
        'full_chart':'R[P^-1]=S3[(P*n)^-1][Q4,Q5,J18,M16]',
        'four_added_weights':[16,20,18,16],
        'finite_bases':'Bfin[P^-1]=Bred[P^-1]=R[P^-1]',
        'remaining_normalization_scope':'P=0 only; some power of P belongs to the global conductor, but its exponent is not computed.',
        'minimality_scope':'Four existing forms suffice; no minimality among arbitrary choices is asserted.'}

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, help='Optional JSON output path; stdout is always written.')
    args = parser.parse_args()
    source_result, context = source_boundary_forms()
    result = {'status': 'PASS', 'field': 'QQ', 'date': '2026-11-27',
              'source_boundary_forms': source_result,
              'scroll_presentation': verify_scroll(),
              'L26_local_model': verify_L26_chart(),
              'polynomial_fibers': verify_polynomial_fibers(context),
              'finite_birational_base': verify_finite_base(context),
              'P_chart_normalization': verify_P_chart(context),
              'P_chart_four_forms': verify_P_chart_four_forms()}
    serialized = json.dumps(result, ensure_ascii=False, indent=2)+'\n'
    if args.output:
        args.output.write_text(serialized)
    print(serialized, end='')


if __name__ == '__main__':
    main()
