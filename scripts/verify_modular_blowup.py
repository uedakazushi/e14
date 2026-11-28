#!/usr/bin/env python3
"""Exact chart identities for the E14/E13 weighted blowup; no period theorem is tested."""
import json
import sympy as sp

x, z = sp.symbols('x z')
weights = (2, 6, 8, 10, 12, 14, 16, 18, 20, 22, 26, 30)
s = {d: sp.Symbol(f's{d}') for d in weights}
hf = x**5 + s[8]*x**3 + s[12]*x**2 + s[16]*x + s[20]
hg = z**2*x**8 + 8*s[2]*x**7 + sum(s[30-4*j]*x**j for j in range(7))
shift = x/z - s[2]/z**2
kf = sp.Poly(sp.expand(z**4 * hf.subs(x, shift)), x)
kg = sp.Poly(sp.expand(z**6 * hg.subs(x, shift)), x)
u = {16-3*i: sp.cancel(z**(16-3*i)*kf.coeff_monomial(x**i)) for i in range(6)}
u.update({24-3*j: sp.cancel(z**(24-3*j)*kg.coeff_monomial(x**j)) for j in range(7)})
assert u[1] == 1
for value in u.values():
    assert sp.denom(value) == 1
fu = x**5 + sum(u[16-3*i]*x**i for i in range(5))
gu = x**8 + sum(u[24-3*j]*x**j for j in range(7))
p = u[4]/5
fc = sp.Poly(sp.expand(fu.subs(x, x-p)), x)
gc = sp.Poly(sp.expand(gu.subs(x, x-p)), x)
v = {20-4*i: fc.coeff_monomial(x**i) for i in range(4)}
v[2] = gc.coeff_monomial(x**7)/8
v.update({30-4*j: gc.coeff_monomial(x**j) for j in range(7)})
assert sp.simplify(fc.coeff_monomial(x**4)) == 0
for d in weights:
    assert sp.expand(v[d]-z**d*s[d]) == 0, d

# Check that recentering is a polynomial change of all 12 target coordinates.
uind = {w: sp.Symbol(f'u{w}') for w in u if w != 1}
ff = x**5 + sum(uind[16-3*i]*x**i for i in range(5))
gg = x**8 + sum(uind[24-3*j]*x**j for j in range(7))
pp = uind[4]/5
ffbar = sp.expand(ff.subs(x, x-pp))
ggbar = sp.expand(gg.subs(x, x-pp))
assert sp.expand(ffbar.subs(x, x+pp)-ff) == 0
assert sp.expand(ggbar.subs(x, x+pp)-gg) == 0

# Positive parameter weights for E14 = z^2+y^3+x^8.
e14_all = sorted(24-3*j-8*i for i in range(2) for j in range(7))
e14_positive = [w for w in e14_all if w > 0]
assert e14_all[0] == -2
assert e14_positive == sorted(u)

# Adjacent exceptional unimodal singularities, with Hodge grading intact.
e13_all = sorted([30-4*j for j in range(9)] + [20-4*j for j in range(4)])
e13_positive = [w for w in e13_all if w > 0]
assert e13_all[0] == -2
assert e13_positive == list(weights)
e12_all = sorted(42-6*j-14*i for i in range(2) for j in range(6))
e12_positive = [w for w in e12_all if w > 0]
assert e12_all[0] == -2
assert e12_positive == [4,10,12,16,18,22,24,28,30,36,42]

# n=2q1^3-q4^2 is nonzero generically on the exceptional divisor.
n = -250*s[8]**3 - 625*s[12]**2
assert n != 0 and not n.has(z)

# Existing base-curve parametrization and its defining positive grading.
A, B = sp.symbols('A B')
base_f = sp.Poly(sp.expand(A*(x-B)**5), x)
base_g = sp.Poly(sp.expand((x-B)**8+8*B*(x-B)**7), x)
assert base_f.coeff_monomial(x**5) == A
assert base_f.coeff_monomial(x**4) == -5*A*B
assert base_g.coeff_monomial(x**6) == -28*B**2
assert base_g.coeff_monomial(x**5) == 112*B**3

print(json.dumps({
    'status': 'passed',
    'identities': len(weights),
    'blowup_weights': weights,
    'coarse_primitive_weights': [d//2 for d in weights],
    'meromorphic_generator_weights': e14_positive,
    'adjacent_holomorphic_E8_weights': e12_positive,
    'n_on_exceptional': str(n),
    'scope': 'Exact polynomial changes and Jacobi weights; no algebraicity, Torelli, or global compactification theorem tested.'
}, indent=2))
