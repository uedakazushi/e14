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

# The transition is triangular in these orders.  Its determinant controls
# the canonical-form comparison on the two-chart space (not yet omega_R).
s_order=[z,s[2],s[8],s[12],s[16],s[20],s[6],s[10],s[14],s[18],s[22],s[26],s[30]]
t_order=[t[k] for k in [1,4,7,10,13,16,6,9,12,15,18,21,24]]
jac=sp.Matrix(t_order).jacobian(s_order)
assert all(jac[i,j]==0 for i in range(13) for j in range(i+1,13))
assert sp.simplify(sp.prod(jac[i,i] for i in range(13))-5*z**27)==0

# Explicit witnesses used to prove that the two discriminant incidences
# have their stated generic multiplicities. These are independent of the
# chart-scaling specialization above; no full universal expansion is used.
i2_residual=sp.Poly((x**6+1)*(x**8+x**2+4),x)
assert sp.gcd(i2_residual,i2_residual.diff()).degree()==0
assert i2_residual.eval(0)!=0
ii_residual=sp.Poly(4*x+27*(x**7+1)**2,x)
assert sp.gcd(ii_residual,ii_residual.diff()).degree()==0
assert ii_residual.eval(0)!=0
eps=sp.symbols('eps')
local_disc=sp.Poly(sp.discriminant(4*x**3+27*(x+eps)**2,x),eps)
assert min(m[0] for m,c in local_disc.terms() if c)==3
print('PASS: all 13 chart coefficients, weights, and inverse substitution.')
print('PASS: exact specialized discriminant exponents 120, resultant 22, quotient 54.')
print('PASS: triangular transition Jacobian is 5*z^27.')
print('PASS: I2/type-II witnesses have no extra multiple roots; local resultant multiplicity is 3.')
print('The specialized check supports, but does not replace, the symbolic transformation proof.')
