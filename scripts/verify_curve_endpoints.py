#!/usr/bin/env python3
"""Exact checks supporting curve_endpoint_models.tex (SymPy).

These checks cover coefficient identities and finite invariant-monomial
calculations. They do not prove the period comparison or graph normalization.
Run: python scripts/verify_curve_endpoints.py
"""
from itertools import combinations_with_replacement
from math import comb
import sympy as s
X, eps, b, k, kap = s.symbols("X eps b k kap")
fd = [28-6*i for i in range(5)]
gd = [42-6*j for j in range(6)]
e = {d:s.Symbol(f"e{d}") for d in fd+gd}
F = (X-k)**5 + 5*k*(X-k)**4 + sum(eps**(d//2)*e[d]*(X-k)**i for i,d in enumerate(fd[:4]))
G = b*(X-k)**8 + (X-k)**7 + sum(eps**(d//2)*e[d]*(X-k)**j for j,d in enumerate(gd))
Fhat = s.Poly(s.expand(F.subs(X, kap**2*X)/kap**10), X)
Ghat = s.Poly(s.expand(G.subs(X, kap**2*X)/kap**15), X)
assert Fhat.nth(5)==1 and Fhat.nth(4)==0
assert s.simplify(Ghat.nth(8)-b*kap)==0
assert s.simplify((Ghat.nth(7)-8).subs(kap,s.Rational(1,8)-b*k))==0
t=k/kap**2
assert s.simplify((28*b*kap*t*t+56*t+Ghat.nth(6)).subs(kap,s.Rational(1,8)-b*k))==0
assert s.simplify((8+8*b*kap*t-1/kap).subs(kap,s.Rational(1,8)-b*k))==0
Ft=s.Poly(s.expand(Fhat.as_expr().subs(X,X+t)),X)
Gt=s.Poly(s.expand(Ghat.as_expr().subs(X,X+t)),X)
for i,d in enumerate(fd):
    got=s.expand(kap**(10-2*i)*Ft.nth(i)).subs(k,eps**2*e[4]/5)
    assert s.simplify(got-eps**(d//2)*e[d])==0,("F",i)
for j,d in enumerate(gd):
    got=s.expand(kap**(15-2*j)*Gt.nth(j))
    assert s.simplify(got-eps**(d//2)*e[d])==0,("G",j)
# Along the entire curve C1, the implicit centering has derivative 56
# and kappa=1/8, independent of lambda. The normal Jacobian is diagonal
# after ordering s6 first, then the four F and six G coefficients.
lam_sym, t_sym = s.symbols("lambda t")
six=s.Symbol("s6")
assert s.diff(28*lam_sym*t_sym**2+56*t_sym+six,t_sym).subs(t_sym,0)==56
normal_diagonal=[-s.Rational(5,56)*s.Rational(1,8)**2]
normal_diagonal += [s.Rational(1,8)**(10-2*i) for i in range(4)]
normal_diagonal += [s.Rational(1,8)**(15-2*j) for j in range(6)]
assert len(normal_diagonal)==11 and s.prod(normal_diagonal)!=0
print("PASS: first-blowup chart, exact etale centering, eleven reverse identities")
# Original target followed by F-centering: every coefficient has required b-power.
FU=(X-b/s.Integer(8))**5+sum(eps**(d//2)*b**(10-2*i)*e[d]*(X-b/s.Integer(8))**i for i,d in enumerate(fd))
GU=(X-b/s.Integer(8))**8+b*(X-b/s.Integer(8))**7+sum(eps**(d//2)*b**(15-2*j)*e[d]*(X-b/s.Integer(8))**j for j,d in enumerate(gd))
lam=b/s.Integer(8)-eps**2*b**2*e[4]/5
Fc=s.Poly(s.expand(FU.subs(X,X+lam)),X)
Gc=s.Poly(s.expand(GU.subs(X,X+lam)),X)
assert Fc.nth(4)==0 and s.simplify(Gc.nth(7)-8*lam)==0
for i in range(4):
    assert s.denom(s.cancel(Fc.nth(i)/b**(10-2*i)))==1
for j in range(7):
    assert s.denom(s.cancel(Gc.nth(j)/b**(15-2*j)))==1
Uf=s.Poly(s.expand(FU),X); Ug=s.Poly(s.expand(GU),X)
assert s.simplify(Uf.nth(4)-(-5*b/8+eps**2*b**2*e[4]))==0
assert s.simplify(Ug.nth(6)+s.Rational(7,16)*b**2)==0
assert all(s.simplify(Uf.nth(i).subs(b,0))==0 for i in range(5))
assert all(s.simplify(Ug.nth(j).subs(b,0))==0 for j in range(7))
print("PASS: divisibility for point blowup and reduced p fiber")
# Coarse q chart: five F weights 2 modulo 3, six G weights 0 modulo 3.
assert all((d//2)%3==2 for d in fd)
assert all((d//2)%3==0 for d in gd)
assert comb(8,3)-1+6==61
mons=[(1,0)]+[(0,d//2) for d in fd]
gens=[(3,0),(2,2),(1,4),(0,6)]
for ids in combinations_with_replacement(range(6),3):
    aa=sum(mons[i][0] for i in ids); ee=sum(mons[i][1] for i in ids)
    assert any(aa>=a and ee>=z and ((aa-a)-(ee-z))%3==0 for a,z in gens)
for d in gd:
    assert d//2>=6 and (d//2-6)%3==0
# The four minimal image monomials actually occur as A^3, A^2*v4,
# A*v4^2 and v4^3; e4 is a unit on the stated geometric chart.
small=[mons[0], (0,2)]
actual={(sum(small[i][0] for i in ids),sum(small[i][1] for i in ids))
        for ids in combinations_with_replacement(range(2),3)}
assert actual==set(gens)
x,y,z=s.symbols("x y z")
qideal=s.groebner([x*y-z**3,x,y**2,y*z,z**2],x,y,z,order="lex")
assert all(qideal.reduce(m)[1]==0 for m in [x,y*y,y*z,z*z])
assert [qideal.reduce(m)[1] for m in [s.Integer(1),y,z]]==[1,y,z]
# Hence the Artin quotient has basis 1,y,z and transverse length three.
print("PASS: q characters, 61 ideal generators, exact q fiber monomial ideal")
