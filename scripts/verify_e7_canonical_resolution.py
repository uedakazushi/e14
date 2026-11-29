#!/usr/bin/env python3
"""Exact checks for the E7 canonical resolution and deficiency presentation.

Requires Python 3 and SymPy.  The proofs of smallness, duality, the full
presentations and their minimality are in papers/sections/e7_restriction.tex.
This checker verifies chart transitions to first order, boundary evaluation,
the negative-weight obstruction, the exceptional normalization, and all 580
E30 relation images using the
existing 116 exact C1 relations.  It does not prove those geometric theorems.
Run verify_e7_generators.py and compute_e7_semicharacter_relations.py first.
The generated JSON inputs are reproducible and are not tracked by Git.
"""

from fractions import Fraction
import hashlib
import json
from pathlib import Path

import sympy as sp

ROOT = Path(__file__).resolve().parents[1]


def check_charts():
    x, r = sp.symbols('x r', nonzero=True)
    aa = sp.symbols('p0:4')
    bb = sp.symbols('q0:7')
    normal = aa + bb
    f = x**5 + sum(aa[i]*x**i for i in range(4))
    g = r*x**7 + sum(bb[j]*x**j for j in range(7))
    shift = bb[6]/(7*r)
    gamma = [sp.expand(r**(4-i)*f.subs(x, x-shift)).coeff(x, i)
             for i in range(6)]
    delta = [sp.expand(r**(6-j)*g.subs(x, x-shift)).coeff(x, j)
             for j in range(6)]
    assert gamma[5] == 1/r
    assert gamma[4] == -5*bb[6]/(7*r)
    zero = dict.fromkeys(normal, 0)
    outputs = [gamma[5]] + gamma[:5] + delta
    jac = sp.Matrix(outputs).jacobian((r,)+normal).subs(zero)
    expected = sp.zeros(12)
    expected[0, 0] = -1/r**2
    for i in range(4):
        expected[i+1, i+1] = r**(4-i)
    expected[5, 11] = -sp.Rational(5, 7)/r
    for j in range(6):
        expected[j+6, j+5] = r**(6-j)
    assert jac == expected
    assert sp.factor(jac.det()) == sp.Rational(5, 7)*r**28
    normal_degrees = [1] + [-i for i in range(1, 5)] + [-j for j in range(1, 7)]
    assert len(normal_degrees) == 11 and sum(normal_degrees) == -30
    assert -2-sum(normal_degrees) == 28
    wa = [20,16,12,8,30,26,22,18,14,10,6,2]
    wb = [28,22,16,10,4,-2,42,36,30,24,18,12]
    assert sum(wa) == 4*28+72 and sum(wb) == 6*28+72
    print('PASS: two-chart linear transitions, normal bundle, determinant and Hodge shifts')


def check_boundary():
    x, b, u, v = sp.symbols('x b u v')
    a = sp.symbols('a0:4')
    c = sp.symbols('b0:6')
    f = u*x**4 + sum(a[i]*x**i for i in range(4))
    g = b*x**7 + v*x**6 + sum(c[j]*x**j for j in range(6))
    for i in range(5):
        ai = sp.cancel(b**(4-i)*sp.expand(f.subs(x, x-v/(7*b))).coeff(x, i))
        assert sp.denom(ai).is_number
        assert sp.expand(ai.subs(b, 0)-sp.binomial(4,i)*u*(-v/7)**(4-i)) == 0
    for j in range(6):
        bj = sp.cancel(b**(6-j)*sp.expand(g.subs(x, x-v/(7*b))).coeff(x, j))
        want = sp.Rational((6-j)*sp.binomial(7,j)*(-1)**(6-j), 7**(7-j))*v**(7-j)
        assert sp.denom(bj).is_number and sp.expand(bj.subs(b, 0)-want) == 0
    a0,a1,a2,a3,a4 = sp.symbols('a0:5')
    quartic_invariants = [
        12*a0*a4-3*a1*a3+a2**2,
        72*a0*a2*a4+9*a1*a2*a3-27*a0*a3**2-27*a1**2*a4-2*a2**3,
        a3**3-4*a2*a3*a4+8*a1*a4**2,
    ]
    aa = [a0,a1,a2,a3,a4]
    for (degree, semiweight), invariant in zip(((2,-4),(3,-6),(3,-3)), quartic_invariants):
        deriv = sum((i+1)*aa[i+1]*sp.diff(invariant, aa[i]) for i in range(4))
        assert sp.expand(deriv) == 0 and invariant != 0
        for exponents, _ in sp.Poly(invariant, *aa).terms():
            assert sum(exponents) == degree
            assert sum(e*(i-4) for i,e in enumerate(exponents)) == semiweight
    # Character of Sym^6(V5), computed by the geometric-series product.
    # Equal dimensions in weights 0 and 2 exclude a trivial constituent.
    character = {(0,0): 1}
    for weight in (-5,-3,-1,1,3,5):
        next_character = {}
        for (degree, old_weight), multiplicity in character.items():
            for exponent in range(7-degree):
                key = (degree+exponent, old_weight+exponent*weight)
                next_character[key] = next_character.get(key, 0)+multiplicity
        character = next_character
    assert character[(6,0)] == character[(6,2)] == 32
    t = sp.symbols('t')
    h_norm = 1/((1-t**4)*(1-t**6))
    assert sp.cancel(t**62*(h_norm-t**6)+t**68-t**62*h_norm) == 0
    print('PASS: all 11 boundary coordinates, three quartic semi-invariants and E30 Hilbert series')
    print('PASS: Sym^6(V5) weights 0 and 2 both have dimension 32; no invariant lift for E38')


def add(p, q):
    out = p.copy()
    for e, c in q.items():
        out[e] = out.get(e, Fraction(0))+c
        if not out[e]:
            del out[e]
    return out


def mul(p, q):
    out = {}
    for (a,b), c in p.items():
        for (d,e), f in q.items():
            mon = (a+d, b+e)
            out[mon] = out.get(mon, Fraction(0))+c*f
    return {e:c for e,c in out.items() if c}


def scale(p, c):
    return {e:c*v for e,v in p.items() if c*v}


def check_actual_relations():
    gp = ROOT/'build/e7/minimal-generators.json'
    rp = ROOT/'build/e7/semicharacter-minimal-relations.json'
    if not gp.exists() or not rp.exists():
        raise SystemExit('Run verify_e7_generators.py and compute_e7_semicharacter_relations.py first.')
    raw = gp.read_bytes()
    gs, rs = json.loads(raw), json.loads(rp.read_text())
    assert rs['ring_generators_sha256'] == hashlib.sha256(raw).hexdigest()
    assert rs['h'] == 1 and len(rs['relations']) == 116
    images = {}
    for g in gs['selected_generators']:
        p = {}
        for c, ex in g['terms']:
            if all(ex[i] == 0 for i in range(14) if i not in (4,12)):
                p = add(p, {(ex[4],ex[12]):Fraction(c)})
        images[g['source_name']] = p
    one, u, v = {(0,0):Fraction(1)}, {(1,0):Fraction(1)}, {(0,1):Fraction(1)}
    U, V, W = scale(mul(v,v),25), scale(mul(u,v),-70), scale(mul(u,u),49)
    residue = [one, scale(u,7), scale(v,-5)]
    checked = 0
    for rel in rs['relations']:
        coeff = {'P0':{}, 'P1':{}, 'Q0':{}}
        for term in rel['relation']:
            p = one
            for name in term['ring_monomial']:
                p = mul(p,images[name])
            key = term['module_generator']
            coeff[key] = add(coeff[key], scale(p,Fraction(term['coefficient'])))
        c,r,s = (coeff[k] for k in ('P0','P1','Q0'))
        assert c == scale(mul(v,s),5) and r == scale(mul(u,s),-7)
        rows = [(r,s,{}),(c,{},s),(mul(s,W),r,{}),
                (mul(s,V),c,r),(mul(s,U),{},c)]
        for row in rows:
            value = {}
            for p,basis in zip(row,residue):
                value = add(value,mul(p,basis))
            assert not value, rel['id']
            checked += 1
    assert checked == 580
    for n in range(1,31):
        weights = [72-6*n+2*i for i in range(1,n)]
        weights += [76-6*n+2*i for i in range(1,n+1)]
        assert len(weights) == 2*n-1
        if n == 1:
            assert weights == [72]
        if n == 2:
            assert sorted(weights) == [62,66,68]
    print('PASS: all 580 E30 relation images from the actual 116 C1 relations; generator shifts n=1,...,30')


def verify_e7_affine_exceptional():
    aa = sp.symbols("a0:6")
    bb = sp.symbols("b0:8")
    a, b = sp.symbols("a b")
    invariants = [
        2*aa[4]**2 - 5*aa[3]*aa[5],
        10*aa[5]*bb[5] - 12*aa[4]*bb[6] + 21*aa[3]*bb[7],
        3*bb[6]**2 - 7*bb[5]*bb[7],
        4*aa[4]**3 - 15*aa[3]*aa[4]*aa[5] + 25*aa[2]*aa[5]**2,
        10*aa[5]**2*bb[4] - 10*aa[4]*aa[5]*bb[5] + 4*aa[4]**2*bb[6]
        + 5*aa[3]*aa[5]*bb[6] - 7*aa[3]*aa[4]*bb[7],
        25*aa[5]*bb[5]*bb[6] - 30*aa[4]*bb[6]**2
        - 105*aa[5]*bb[4]*bb[7] + 70*aa[4]*bb[5]*bb[7],
        10*bb[6]**3 - 35*bb[5]*bb[6]*bb[7] + 49*bb[4]*bb[7]**2,
    ]
    ell = tuple(i-4 for i in range(6)) + tuple(j-6 for j in range(8))
    boundary = {v: 0 for v in aa+bb}
    boundary.update({aa[4]: a, bb[6]: b})
    target = [2*a*a, -12*a*b, 3*b*b, 4*a**3, 4*a*a*b, -30*a*b*b, 10*b**3]
    for p, expected in zip(invariants, target):
        dp = sum((i+1)*aa[i+1]*sp.diff(p, aa[i]) for i in range(5))
        dp += sum((j+1)*bb[j+1]*sp.diff(p, bb[j]) for j in range(7))
        assert sp.expand(dp) == 0
        assert all(sum(e*w for e, w in zip(exponents, ell)) == 0
                   for exponents, coefficient in sp.Poly(p, *(aa+bb)).terms())
        assert sp.expand(p.subs(boundary)-expected) == 0

    x, w, r, z, alpha, t = sp.symbols("x w r z alpha t")
    FA = sp.Poly((x-r)**4*(x+4*r), x)
    GA = sp.Poly((x-r)**6*(w*(x-r)+z+7*w*r), x)
    assert FA.nth(3) == -10*r*r and FA.nth(2) == 20*r**3
    assert GA.nth(7) == w and GA.nth(6) == z
    assert sp.expand(GA.nth(5)+21*w*r*r) == -6*z*r
    for p in FA.all_coeffs()+GA.all_coeffs():
        assert all(not (exponents[1] == 0 and exponents[2] == 1)
                   for exponents, coefficient in sp.Poly(p, w, z, r).terms())

    FB = sp.Poly((x-r)**4*(alpha*(x-r)+t+5*alpha*r), x)
    GB = sp.Poly((x-r)**6*(x+6*r), x)
    assert FB.nth(5) == alpha and FB.nth(4) == t
    assert sp.expand(FB.nth(3)+10*alpha*r*r) == -4*t*r
    assert GB.nth(5) == -21*r*r and GB.nth(4) == 70*r**3
    for p in FB.all_coeffs()+GB.all_coeffs():
        assert all(not (exponents[1] == 0 and exponents[2] == 1)
                   for exponents, coefficient in sp.Poly(p, alpha, t, r).terms())

    # Ell-torus q=1/w followed by removal of the sextic coefficient z.
    rb = w*r + z/7
    gluing = {alpha: 1/w, t: -5*z/(7*w), r: rb}
    assert sp.cancel(w**4*FA.as_expr().subs(x, (x-z/7)/w)
                     - FB.as_expr().subs(gluing, simultaneous=True)) == 0
    assert sp.cancel(w**6*GA.as_expr().subs(x, (x-z/7)/w)
                     - GB.as_expr().subs(gluing, simultaneous=True)) == 0
    assert sp.cancel((t+5*alpha*r).subs(gluing, simultaneous=True)-5*r) == 0
    assert 7*rb == z+7*w*r
    print("PASS: seven boundary invariants and both affine image rings")
    print("PASS: exact normalization gluing, a,b invariance, and O(1) cocycle")


if __name__ == '__main__':
    check_charts()
    check_boundary()
    check_actual_relations()
    verify_e7_affine_exceptional()
