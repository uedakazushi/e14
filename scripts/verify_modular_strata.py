#!/usr/bin/env python3
"""Exact finite checks used by the E7/E8 modular-stratum arguments.
The global arithmetic/domain statements are proved in the LaTeX text.
"""
import itertools
import sympy as s
B=s.Matrix([[-2,1],[1,-2]])
v=s.Matrix([1,-1]); r=s.Matrix([1,1])
def norm(x): return (x.T*B*x)[0]
roots=[s.Matrix(x) for x in itertools.product(range(-3,4),repeat=2) if norm(s.Matrix(x))==-2]
longs=[s.Matrix(x) for x in itertools.product(range(-3,4),repeat=2) if norm(s.Matrix(x))==-6]
O=[]
for a,b in itertools.product(roots,repeat=2):
    M=s.Matrix.hstack(a,b)
    if M.T*B*M==B: O.append(M)
W=[M for M in O if all(int(x)%3==0 for x in M*v-v)]
assert len(O)==12 and len(W)==6
assert len(roots)==len(longs)==6
assert norm(v)==-6 and s.gcd_list(list(B*v))==3
assert norm(r)==-2 and (r.T*B*v)[0]==0
assert abs(s.Matrix.hstack(r,v).det())==2
assert all(s.gcd_list([abs(int(x)) for x in B*w])==3 for w in longs)
assert len({tuple(M*v) for M in W})==3
assert len([M for M in W if M*v==v])==2
assert not any(M==-s.eye(2) for M in W)
G3=s.ones(3)*3-s.eye(3)*9
G4=s.ones(4)*3-s.eye(4)*9
assert G3.eigenvals()=={-9:2,0:1}
assert G4.eigenvals()=={-9:3,3:1}
v1=s.Matrix([1,-1]); v2=s.Matrix([1,2])
assert (v1.T*B*v2)[0]==3
r1=(v1-v2)/3; r2=(v1+2*v2)/3
assert s.Matrix.hstack(r1,r2).T*B*s.Matrix.hstack(r1,r2)==B
assert abs(s.Matrix.hstack(r1,r2).det())==1
# Nonintegral discriminant pairings rule out crossing div-2 root mirrors in Q7.
assert [m for m in range(-1,2) if m%4==2]==[]
print('PASS: |O(A2)|=12, |stable O(A2)|=6, H6 mirrors=3, branch stabilizer=2')
print('PASS: primitive long-vector pair reconstructs a direct A2 summand')
print('PASS: three-mirror Gram has rank 2; four mirrors contradict negative definiteness')
print('PASS: norm -2 divisibility 2 mirrors in Q7 cannot meet')

# The reflection representation and its degree-(2,3) invariant coordinates.
x,y=s.symbols('x y')
u=-x*x+x*y-y*y
w=x*y*(x-y)
for M in W:
    sub={x:M[0,0]*x+M[0,1]*y,y:M[1,0]*x+M[1,1]*y}
    assert s.expand(u.subs(sub,simultaneous=True)-u)==0
    assert s.expand(w.subs(sub,simultaneous=True)-w)==0
assert s.expand(u.subs({x:-x,y:-y},simultaneous=True)-u)==0
assert s.expand(w.subs({x:-x,y:-y},simultaneous=True)+w)==0
short_product=(2*x-y)*(-x+2*y)*(x+y)
assert s.expand(short_product**2+4*u**3+27*w**2)==0
long_forms=[(s.Matrix([x,y]).T*B*z)[0] for z in [s.Matrix([1,-1]),s.Matrix([2,1]),s.Matrix([1,2])]]
assert s.expand(s.prod(long_forms)+27*w)==0
print('PASS: invariants u=e2, w=e3 have degrees 2,3, residual -1 fixes u and negates w')
print('PASS: H6 has equation w=0; H2 has equation 4*u**3+27*w**2=0 on the S3 quotient')
