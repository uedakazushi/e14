#!/usr/bin/env python3
"""QQ-certified finite, possibly nonreduced quotients of the seven-source ideal.

Each chart substitution is explicit.  A monic rational Groebner basis is
recomputed.  Small algebras are certified by rational source reductions and
all S pairs (including Buchberger's product criterion).  For full b7 fibers,
we instead build rational multiplication matrices, check every commutator,
check that the chosen monomials applied to 1 form the displayed vector basis,
and check that the source equations annihilate 1.  This gives an actual QQ
representation regardless of any unverified Groebner-basis properties.
All matrix/substitution denominators must be units modulo p.  The resulting
free Z_(p) representation makes finite-field ranks characteristic-zero lower
bounds.  No equality with the complete scheme-theoretic fiber is required.

We require only a further quotient of the source algebra; no inverse ideal
membership or generic-family faithfulness is assumed.  Nilpotent directions
are retained.  The optional b7 jet imposes a5**r = b8**r = 0 and may lose
essential information.  Full b7 bases are much more expensive over QQ.

Dependencies: SymPy, NumPy.  Installing python-flint optionally accelerates
exact rational arithmetic; it does not alter the certification checks.
"""
from functools import lru_cache
from itertools import combinations
import time,json,hashlib
import sympy as sp
import numpy as np
from sympy.polys.orderings import monomial_key
from compute_even_quotient import a,b,variables
from verify_source_quotient import seven_source_equations

@lru_cache(None)
def seven(): return tuple(seven_source_equations())

def specialize_b0(fiber,value,p=32003):
 """Reuse a certified algebra, changing the free coefficient b0 only.

 For an ell=0 source monomial of bidegree (d,e), its b0 exponent r obeys
 0 <= d + 2*(e-r) - 6*r, since ell(a_i)<=1 and ell(b_j)<=2 for j>0.
 Thus deg_b0 <= floor((d+2*e)/8) <= floor(k/24), where k=4*d+6*e.
 Consequently 4, 5, or 6 distinct values suffice in the b0 direction for
 weights <=88, <=96, or <=136, respectively, when their differences are
 units modulo p.  This does not assert faithfulness in other directions.
 """
 assert all(b[0] not in equation.free_symbols for equation in seven())
 info,source_matrices,tensor,unit=fiber
 assert info['field_prime']==p
 value=sp.Rational(value);assert value.q%p
 info=dict(info);info['parameters']=list(info['parameters'])
 parameter_index={'a5':2,'b8':0,'b7':1,'b8_linear':1}[info['chart']]
 info['parameters'][parameter_index]=str(value)
 info['reused_QQ_algebra_at_new_b0']=True
 info['seconds']=0.0
 matrices=list(source_matrices)
 matrices[len(a)]=np.eye(len(unit),dtype=np.int64)*(int(value.p)*pow(int(value.q),-1,p)%p)
 return info,matrices,tensor,unit

def _certify_matrices(exact,basis,v,equations,p):
 """Certify a cyclic QQ representation without verifying all S pairs."""
 R=exact[0].ring;N=len(basis);index={m:i for i,m in enumerate(basis)}
 try:
  from flint import fmpq_mat,fmpq
  def scalar(c):return fmpq(int(c.numerator),int(c.denominator))
  def matrix(rows):return fmpq_mat([[scalar(c) if c else 0 for c in row] for row in rows])
  backend='python-flint'
 except ImportError:
  def scalar(c):return sp.Rational(int(c.numerator),int(c.denominator))
  def matrix(rows):return sp.Matrix([[scalar(c) if c else 0 for c in row] for row in rows])
  backend='sympy'
 matrices=[];modular=[]
 for i in range(len(v)):
  rows=[[0]*N for _ in range(N)];mod_rows=np.zeros((N,N),dtype=np.int64)
  for col,m in enumerate(basis):
   n=tuple(e+(i==j) for j,e in enumerate(m))
   for mon,c in R.from_dict({n:sp.QQ.one}).rem(exact).items():
    assert mon in index and int(c.denominator)%p
    rows[index[mon]][col]=c
    mod_rows[index[mon],col]=int(c.numerator)*pow(int(c.denominator),-1,p)%p
  matrices.append(matrix(rows));modular.append(mod_rows)
 for x,y in combinations(matrices,2):assert x*y==y*x
 unit=matrix([[int(i==index[(0,)*len(v)])] for i in range(N)])
 @lru_cache(None)
 def value(m):
  if not any(m):return unit
  i=next(i for i,e in enumerate(m) if e)
  return matrices[i]*value(tuple(e-(i==j) for j,e in enumerate(m)))
 for col,m in enumerate(basis):
  assert value(m)==matrix([[int(i==col)] for i in range(N)])
 zero=matrix([[0] for _ in range(N)])
 for equation in equations:
  out=matrix([[0] for _ in range(N)])
  for m,c in R.from_expr(equation).items():out+=scalar(c)*value(m)
  assert out==zero
 return modular,{'QQ_certificate':'commuting_multiplication_matrices',
                 'QQ_commutators':len(matrices)*(len(matrices)-1)//2,
                 'QQ_cyclic_basis':N,'rational_matrix_backend':backend}

def make_fiber(chart,parameters,p=32003,jet_power=0):
 assert sp.isprime(p) and 2 < p < 1000000
 assert len(parameters)==6 and jet_power>=0
 t=time.monotonic(); F=seven();q=list(map(sp.Rational,parameters))
 if chart=='a5':
  A0,A1,B0,B1,B2,B3=q
  sub={a[0]:A0,a[1]:A1,a[2]:0,a[3]:0,a[4]:0,a[5]:1,b[0]:B0,b[1]:B1,b[2]:B2,b[3]:B3,b[4]:-sp.Rational(2,3)*A1*b[8],b[5]:0}
  v=(b[6],b[7],b[8])
 elif chart=='b8':
  B0,B1,B2,B3,B5,B6=q
  sub={b[0]:B0,b[1]:B1,b[2]:B2,b[3]:B3,b[4]:-sp.Rational(15,56)*B6**2,b[5]:B5,b[6]:B6,b[7]:0,b[8]:1}
  linear=[F[i].subs(sub) for i in [1,5,6]]
  sols=sp.solve(linear,(a[0],a[1],a[2]),dict=True)
  if len(sols)!=1:raise ValueError('bad linear slice')
  sub.update(sols[0]);v=a[3:]
 elif chart=='b8_linear':
  A1,B0,B1,B2,B3,B6=q
  sub={a[1]:A1,b[0]:B0,b[1]:B1,b[2]:B2,b[3]:B3,b[4]:-sp.Rational(15,56)*B6**2,b[6]:B6,b[7]:0,b[8]:1}
  sub.update(sp.solve([F[i].subs(sub) for i in [1,5]],(a[0],a[2]),dict=True)[0]);v=(*a[3:],b[5])
 else:
  assert chart=='b7'
  A0,B0,B1,B2,B3,B4=q
  sub={a[0]:A0,b[0]:B0,b[1]:B1,b[2]:B2,b[3]:B3,b[4]:B4,b[6]:0,b[7]:1}
  v=(*a[1:],b[5],b[8])
 f=[sp.expand(g.subs(sub,simultaneous=True)) for g in F];f=[g for g in f if g!=0]
 if chart=='b7' and jet_power:f += [a[5]**jet_power,b[8]**jet_power]
 g=sp.groebner(f,*v,order='grevlex',domain=sp.QQ)
 assert g.is_zero_dimensional
 polys=[sp.Poly(h,*v,domain=sp.QQ) for h in g.polys]
 order=monomial_key('grevlex'); rules=[]
 for h in polys:
  terms=dict(h.terms());lm=max(terms,key=order);lc=terms[lm]
  terms={m:c/lc for m,c in terms.items()}
  rules.append((lm,terms))
 matrix_certificate=(chart=='b7' and not jet_power)
 # For small algebras, certify a quotient killing the source equations.
 # No inverse membership proof is needed for a further quotient.
 if not matrix_certificate:
  for h in f:assert g.reduce(h)[1]==0
 # Independent rational polynomial arithmetic checks Buchberger's criterion.
 # Coprime leading monomials satisfy the product criterion exactly.
 from sympy.polys.rings import ring
 R,*_ = ring(','.join(map(str,v)),sp.QQ,order='grevlex')
 exact=[R.from_dict({m:sp.QQ.from_sympy(c) for m,c in row.items()}) for _,row in rules]
 pair_count=0;product_count=0
 for x,y in (() if matrix_certificate else combinations(exact,2)):
  lm,ln=x.LM,y.LM
  if all(not(i and j) for i,j in zip(lm,ln)):
   product_count+=1;continue
  L=tuple(max(i,j) for i,j in zip(lm,ln))
  sx=tuple(i-j for i,j in zip(L,lm));sy=tuple(i-j for i,j in zip(L,ln))
  assert not (x.mul_monom(sx)/x.LC-y.mul_monom(sy)/y.LC).rem(exact)
  pair_count+=1
 leads=[r[0] for r in rules]
 seen={(0,)*len(v)};todo=list(seen)
 while todo:
  m=todo.pop()
  for i in range(len(v)):
   n=tuple(e+(j==i) for j,e in enumerate(m))
   if n in seen or any(all(x<=y for x,y in zip(l,n)) for l in leads):continue
   seen.add(n);todo.append(n)
   if len(seen)>500:raise ValueError('fiber too large')
 basis=sorted(seen,key=lambda m:(sum(m),m));index={m:i for i,m in enumerate(basis)};N=len(basis)
 assert N*p*p < np.iinfo(np.int64).max
 rational_proof={'QQ_certificate':'groebner_basis'}
 certified_matrices=None
 if matrix_certificate:
  certified_matrices,rational_proof=_certify_matrices(exact,basis,v,f,p)
 def mod(c):
  c=sp.Rational(c);assert c.q%p
  return int(c.p)*pow(int(c.q),-1,p)%p
 field_rules=[(lm,{m:mod(c) for m,c in row.items() if m!=lm}) for lm,row in rules]
 def normal(poly):
  todo={m:c%p for m,c in poly.items() if c%p};out={}
  while todo:
   m=max(todo,key=order);c=todo.pop(m)
   for lm,tail in field_rules:
    if all(i<=j for i,j in zip(lm,m)):
     shift=tuple(j-i for i,j in zip(lm,m))
     for n,z in tail.items():
      target=tuple(i+j for i,j in zip(n,shift));value=(todo.get(target,0)-c*z)%p
      if value:todo[target]=value
      else:todo.pop(target,None)
     break
   else:out[m]=c
  return out
 matrices=[]
 for i in range(len(v)):
  mat=np.zeros((N,N),dtype=np.int64)
  for col,m in enumerate(basis):
   n=tuple(e+(i==j) for j,e in enumerate(m))
   for mon,c in normal({n:1}).items():mat[index[mon],col]=c
  matrices.append(mat)
 if certified_matrices is not None:
  # Independent rational and modular reduction paths must give the same maps.
  assert all(np.array_equal(x,y) for x,y in zip(matrices,certified_matrices))
 ident=np.eye(N,dtype=np.int64);basis_matrices={basis[0]:ident}
 for m in basis[1:]:
  i=next(i for i,e in enumerate(m) if e);lower=tuple(e-(i==j) for j,e in enumerate(m))
  basis_matrices[m]=(matrices[i]@basis_matrices[lower])%p
 tensor=np.stack([basis_matrices[m] for m in basis])
 @lru_cache(None)
 def monomial_matrix(m):
  if not any(m):return ident
  i=next(i for i,e in enumerate(m) if e)
  return (matrices[i]@monomial_matrix(tuple(e-(i==j) for j,e in enumerate(m))))%p
 def expression_matrix(expr):
  out=np.zeros((N,N),dtype=np.int64)
  for m,c in sp.Poly(expr,*v,domain=sp.QQ).terms():
   out=(out+mod(c)*monomial_matrix(m))%p
  return out
 source_matrices=[expression_matrix(sub.get(z,z)) for z in variables]
 unit=np.zeros(N,dtype=np.int64);unit[0]=1
 # Check every source equation in the reduced multiplication representation.
 # The rational S-pair or commuting-matrix audit above certifies the lift.
 @lru_cache(None)
 def raw_mon(m):
  if not any(m):return unit
  i=next(i for i,e in enumerate(m) if e);lower=tuple(e-(i==j) for j,e in enumerate(m))
  return (source_matrices[i]@raw_mon(lower))%p
 for eq in F:
  out=np.zeros(N,dtype=np.int64)
  for m,c in sp.Poly(eq,*variables).terms():out=(out+mod(c)*raw_mon(m))%p
  assert not np.any(out)
 info={'chart':chart,'jet_power':jet_power if chart=='b7' else 0,'parameters':list(map(str,q)),'dimension':N,'QQ_S_pairs':pair_count+product_count,'QQ_S_pairs_reduced':pair_count,'QQ_S_pairs_product_criterion':product_count,'QQ_basis_polynomials':len(polys),'QQ_basis_terms':sum(len(h.terms()) for h in polys),'seconds':round(time.monotonic()-t,3)}
 info['QQ_source_equations_zero']=True
 info['field_prime']=p
 info.update(rational_proof)
 info['denominators_units_mod_p']=True
 info['variables']=list(map(str,v))
 info['standard_monomials']=[list(m) for m in basis]
 canonical=[[[list(m),str(c)] for m,c in sorted(row.items())] for _,row in rules]
 info['QQ_groebner_sha256']=hashlib.sha256(json.dumps(canonical,separators=(',',':')).encode()).hexdigest()
 return info,source_matrices,tensor,unit
