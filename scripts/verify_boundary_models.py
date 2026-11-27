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
        'scope': 'Complete local presentations and conductor proofs are in the manuscript. Equality of the entire reduced finite base with R on P!=0 remains undecided.'}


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
              'P_chart_normalization': verify_P_chart(context)}
    serialized = json.dumps(result, ensure_ascii=False, indent=2)+'\n'
    if args.output:
        args.output.write_text(serialized)
    print(serialized, end='')


if __name__ == '__main__':
    main()
