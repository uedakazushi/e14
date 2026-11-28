#!/usr/bin/env python3
"""Exact E8 slice and weighted graph identities. No period theorem is tested."""
import json
import sympy as sp
x, r, a, g, alpha, gamma = sp.symbols('x r a g alpha gamma')
weights = (4,10,12,16,18,22,24,28,30,36,42)
e = {d: sp.Symbol(f'e{d}') for d in weights}
F = alpha*x**5 + sum(e[28-6*i]*x**i for i in range(5))
G = gamma**2*x**8 + x**7 + sum(e[42-6*j]*x**j for j in range(6))
shift = x-1/(8*gamma**2)
Fc = sp.Poly(sp.expand(F.subs(x, shift)), x)
Gc = sp.Poly(sp.expand(G.subs(x, shift)), x)
t = {16-3*i: gamma**(4-i)*Fc.coeff_monomial(x**i) for i in range(6)}
t.update({24-3*j: gamma**(6-j)*Gc.coeff_monomial(x**j) for j in range(7)})
U = {w: sp.cancel(((r*g)**w*value).subs({alpha:r**2*a,gamma:r**3*g})) for w,value in t.items()}
B = g**2/8
FU = a*(x-B)**5 + sum(r**(28-6*i)*g**(20-4*i)*e[28-6*i]*(x-B)**i for i in range(5))
GU = (x-B)**8 + g**2*(x-B)**7 + sum(r**(42-6*j)*g**(30-4*j)*e[42-6*j]*(x-B)**j for j in range(6))
FU, GU = sp.Poly(sp.expand(FU),x), sp.Poly(sp.expand(GU),x)
assert GU.coeff_monomial(x**7) == 0
assert GU.coeff_monomial(x**8) == 1
assert U[1] == a
assert U[6] == -sp.Rational(7,16)*g**4
for i in range(6):
    w=16-3*i
    assert sp.expand(U[w]-FU.coeff_monomial(x**i)) == 0
for j in range(7):
    w=24-3*j
    assert sp.expand(U[w]-GU.coeff_monomial(x**j)) == 0
# Polynomial regularity and the two torus characters.
vars_ = (r,a,g)+tuple(e[d] for d in weights)
h_weights = (-1,0,0)+weights
bl_weights = (-1,2,3)+(0,)*len(weights)
for w,value in U.items():
    p=sp.Poly(value,*vars_)
    for monom,coeff in p.terms():
        assert all(i>=0 for i in monom)
        assert sum(i*j for i,j in zip(monom,h_weights)) == 0
        assert sum(i*j for i,j in zip(monom,bl_weights)) == 2*w
        assert monom[0]%2 == 0 and monom[2]%2 == 0
# Exceptional map equals the existing base-curve parametrization.
baseF=sp.Poly(sp.expand(a*(x-B)**5),x)
baseG=sp.Poly(sp.expand((x-B)**8+8*B*(x-B)**7),x)
for i in range(6):
    assert sp.expand(U[16-3*i].subs(r,0)-baseF.coeff_monomial(x**i))==0
for j in range(7):
    assert sp.expand(U[24-3*j].subs(r,0)-baseG.coeff_monomial(x**j))==0
# Coarse curve-side coordinates: epsilon=r^2, b=g^2, a=1.
epsilon,bcurve=sp.symbols('epsilon bcurve')
Uc={}
for w,value in U.items():
    p=sp.Poly(value,r,g)
    Uc[w]=sp.expand(sum(coeff*epsilon**(mr//2)*bcurve**(mg//2)
                        for (mr,mg),coeff in p.terms()).subs(a,1))
FC=sp.Poly(sp.expand(sum(Uc[16-3*i]*x**i for i in range(6))),x)
GC=sp.Poly(sp.expand(x**8+sum(Uc[24-3*j]*x**j for j in range(7))),x)
FCbar=sp.Poly(sp.expand(FC.as_expr().subs(x,x+bcurve/8)),x)
GCbar=sp.Poly(sp.expand(GC.as_expr().subs(x,x+bcurve/8)),x)
assert GCbar.coeff_monomial(x**7)==bcurve
assert GCbar.coeff_monomial(x**6)==0
for i in range(5):
    d=28-6*i
    assert sp.cancel(FCbar.coeff_monomial(x**i)/bcurve**(10-2*i))-epsilon**(d//2)*e[d]==0
for j in range(6):
    d=42-6*j
    assert sp.cancel(GCbar.coeff_monomial(x**j)/bcurve**(15-2*j))-epsilon**(d//2)*e[d]==0

# q1 gives an honest additive-group slice, unlike a merely formal centering.
a0,a1,a2,a3,a4,a5=sp.symbols('a0 a1 a2 a3 a4 a5')
a_vars=(a0,a1,a2,a3,a4,a5)
def D(f):
    return sp.expand(sum(sp.diff(f,a_vars[i])*(i+1)*a_vars[i+1] for i in range(5)))
q1=2*a4**2-5*a3*a5
pnum=a3*a4-5*a2*a5
assert D(q1)==0
assert sp.expand(D(pnum)-2*q1)==0
# Transversality of b7=1,b6=0 to Ga semidirect Gm_ell.
assert sp.Matrix([[7,0],[8*gamma**2,1]]).det()==7
# Optional transverse discriminant check; not used to identify coefficient and period stacks.
y,b=sp.symbols('y b')
res=sp.factor(sp.resultant(9*y**2-2*alpha**2*y-3*alpha*b,
                           15*y**2-3*alpha**2*y-4*alpha*b,y))
assert res==3*alpha**2*b*(alpha**3+27*b)
print(json.dumps({
 'status':'passed',
 'target_weights':sorted(U),
 'polynomial_coordinates':len(U),
 'stack_normal_weights':[2,3],
 'generic_coarse_normal_weights':[1,3],
 'curve_normal_weights':[d//2 for d in weights],
 'no_common_zero_witnesses':{'U1':str(U[1]),'U6':str(U[6])},
 'exceptional_map':'[a:g] -> [a:g^2/8] in P(1,3)',
 'torus_characters':{'Hodge':0,'blowup':'2*w'},
 'ga_slice':'D((a3*a4-5*a2*a5)/(2*q1))=1',
 'scope':'Exact coefficient identities; the geometric quotient and graph arguments are mathematical proofs, not tested by this script.'
},indent=2))
