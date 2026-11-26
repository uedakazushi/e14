#!/usr/bin/env python3
"""Reproduce the two Weierstrass chart changes and discriminant scaling.
Requires SymPy. No network or generated files. Exact rational arithmetic.
"""
import sympy as sp
x,z=sp.symbols('x z')
s={k:sp.Symbol('s'+str(k)) for k in [2,6,8,10,12,14,16,18,20,22,26,30]}
h8=x**5+s[8]*x**3+s[12]*x**2+s[16]*x+s[20]
h12=z**2*x**8+8*s[2]*x**7+sum(s[30-4*j]*x**j for j in range(7))
k8=sp.Poly(sp.expand(z**4*h8.subs(x,x/z-s[2]/z**2)),x)
k12=sp.Poly(sp.expand(z**6*h12.subs(x,x/z-s[2]/z**2)),x)
t={16-3*i:k8.nth(i) for i in range(6)}
t.update({24-3*j:k12.nth(j) for j in range(7)})
assert sp.simplify(t[1]-1/z)==0
assert sp.simplify(t[4]+5*s[2]/z**2)==0
assert k12.nth(8)==1 and k12.nth(7)==0
# Every Laurent term has the claimed automorphic weight.
for weight,p in t.items():
 for term in sp.Add.make_args(sp.expand(p)):
  powers=term.as_powers_dict()
  assert sum(k*powers.get(v,0) for k,v in s.items())-powers.get(z,0)==weight
# Exact inverse variable change.
assert sp.expand(z**(-4)*k8.as_expr().subs(x,z*x+s[2]/z)-h8)==0
assert sp.expand(z**(-6)*k12.as_expr().subs(x,z*x+s[2]/z)-h12)==0
# A generic exact specialization, to check exponent/sign conventions for
# both discriminant and resultant. The symbolic exponent proof is in the paper.
values={z:sp.Integer(2),**{v:sp.Integer((k%7)+1) for k,v in s.items()}}
f=sp.Poly(h8.subs(values),x);g=sp.Poly(h12.subs(values),x)
F=sp.Poly(k8.as_expr().subs(values),x);G=sp.Poly(k12.as_expr().subs(values),x)
d=sp.discriminant(4*f.as_expr()**3+27*g.as_expr()**2,x)
D=sp.discriminant(4*F.as_expr()**3+27*G.as_expr()**2,x)
r=sp.resultant(f,g,x);R=sp.resultant(F,G,x)
assert r!=0 and d!=0
assert D==2**120*d
assert R==2**22*r
assert sp.cancel(D/R**3-2**54*d/r**3)==0
print('PASS: all 13 chart coefficients, weights, and inverse substitution.')
print('PASS: exact specialized discriminant exponents 120, resultant 22, quotient 54.')
print('The specialized check supports, but does not replace, the symbolic transformation proof.')
