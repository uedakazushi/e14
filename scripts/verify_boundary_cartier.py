#!/usr/bin/env python3
"""Verify finite root sums and coefficient identities used in boundary_modifications.

This checks exact lattice arithmetic and polynomial formulas, not Looijenga's
Cartier criterion, the period comparison, or the global normalization arguments.
Requires SymPy, already used by the adjacent small checkers.
"""
from fractions import Fraction as F
from itertools import combinations, product

import sympy as sp


def outer_sum(vectors, n):
    return [[sum((v[i] * v[j] for v in vectors), F(0))
             for j in range(n)] for i in range(n)]


def sign_representatives(roots):
    return [r for r in roots if next(x for x in r if x) > 0]


e8 = []
for i, j in combinations(range(8), 2):
    for si, sj in product((-1, 1), repeat=2):
        v = [F(0)] * 8
        v[i], v[j] = F(si), F(sj)
        e8.append(tuple(v))
for signs in product((-1, 1), repeat=8):
    if sum(s < 0 for s in signs) % 2 == 0:
        e8.append(tuple(F(s, 2) for s in signs))
assert len(e8) == len(set(e8)) == 240
assert all(sum(x*x for x in r) == 2 for r in e8)
e8_pairs = sign_representatives(e8)
assert len(e8_pairs) == 120
assert outer_sum(e8_pairs, 8) == [
    [F(30 if i == j else 0) for j in range(8)] for i in range(8)
]

a2 = []
long = []
for i in range(3):
    for j in range(3):
        if i != j:
            v = [F(0)] * 3
            v[i], v[j] = F(1), F(-1)
            a2.append(tuple(v))
    r = tuple(F(2 if k == i else -1) for k in range(3))
    long.extend((r, tuple(-x for x in r)))
assert len(set(a2)) == len(set(long)) == 6
alpha, beta = (F(1), F(-1), F(0)), (F(0), F(1), F(-1))
for r in long:
    assert sum(x*x for x in r) == 6
    assert all(sum(x*y for x, y in zip(r, s)) % 3 == 0
               for s in (alpha, beta))
projector = [[F(i == j) - F(1, 3) for j in range(3)] for i in range(3)]
assert outer_sum(sign_representatives(a2), 3) == [
    [3*x for x in row] for row in projector
]
assert outer_sum([tuple(x/3 for x in r)
                  for r in sign_representatives(long)], 3) == projector
assert 30 == 3 + 27
assert 3**2 * 2 > 6  # an E8 component in 3 E8 cannot occur in H6
assert 2**2 * 2 > 2  # an E8 component in 2 E8 cannot occur in the E7 div-2 mirror
# A1 generator has norm 2, so its primitive functional r/2 has square q_A1/2.
assert F(2, 2)**2 / 2 == F(1, 2)
assert 30 == F(3, 2) + F(57, 2)
assert len([v for v in product((0, 1), repeat=2) if v != (0, 0)]) == 3
print("PASS: E8/A2 root sums; primitive forms; ratios 27 and 57; E7 parity classes")

x, A, r, a, b = sp.symbols("x A r a b")
s = x-r
f = sp.expand(A*s**5+a*s**4)
g = sp.expand(s**8+8*r*s**7+b*s**6)
pf, pg = sp.Poly(f, x), sp.Poly(g, x)
assert pf.nth(5) == A
assert pf.nth(4) == a-5*A*r
assert pg.nth(8) == 1 and pg.nth(7) == 0
assert pg.nth(6) == b-28*r**2
assert pg.nth(5) == 112*r**3-6*b*r
assert sp.expand(56*r**3+6*pg.nth(6)*r+pg.nth(5)) == 0
assert sp.diff(g, x, 5).subs(x, r) == 0
assert sp.expand(f.subs({a:0, b:0})-A*s**5) == 0
assert sp.expand(g.subs({a:0, b:0})-s**7*(x+7*r)) == 0

weights = {A:1, r:3, a:4, b:6}
for i in range(6):
    for monomial, _ in sp.Poly(pf.nth(i), A, r, a, b).terms():
        assert sum(m*weights[v] for m,v in zip(monomial,(A,r,a,b))) == 16-3*i
for j in range(7):
    for monomial, _ in sp.Poly(pg.nth(j), A, r, a, b).terms():
        assert sum(m*weights[v] for m,v in zip(monomial,(A,r,a,b))) == 24-3*j

dA, dr, da, db = sp.symbols("dA dr da db")
df = sum(sp.diff(f,v)*dv for v,dv in ((A,dA),(r,dr),(a,da),(b,db)))
dg = sum(sp.diff(g,v)*dv for v,dv in ((A,dA),(r,dr),(a,da),(b,db)))
assert sp.expand(df-(dA*s**5+(da-5*A*dr)*s**4-4*a*dr*s**3)) == 0
assert sp.expand(dg-((db-56*r*dr)*s**6-6*b*dr*s**5)) == 0
kernel = {a:0,b:0,dA:0,dr:1,da:5*A,db:56*r}
assert sp.expand(df.subs(kernel)) == sp.expand(dg.subs(kernel)) == 0
assert 3*4 == 2*6 == 12 and 3*2 == 2*3
print("PASS: boundary coefficients; monic cubic; weights; differential; graph ideal")

vU, vV, vW, vE = map(sp.Matrix, [(-1,-2),(1,0),(0,1),(1,3)])
assert vU+vV+2*vW == sp.zeros(2,1)
assert 3*vU+vV+2*vE == sp.zeros(2,1)
assert sp.det(sp.Matrix.hstack(vE,vU)) == 1
assert sp.det(sp.Matrix.hstack(vV,vE)) == 3
assert sp.det(sp.Matrix.hstack(vU,vV)) == 2
print("PASS: generic cusp toric link P(1,1,2) -> P(1,2,3)")
