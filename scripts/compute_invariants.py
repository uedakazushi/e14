#!/usr/bin/env python3
"""Exact bounded-weight computation for the E14 Weierstrass semi-invariant algebra.
D f_i=(i+1)f_(i+1), D g_i=(i+1)g_(i+1), D g_7=8c².
Use k weights 4,6,3 and torus weights 2i-8,2i-12,2.
The period comparison identifies this algebra with A(tilde O^+(Q)).
No assertion that bounded-weight generators generate the entire algebra.
"""
import sys,json,argparse
from pathlib import Path
from functools import lru_cache
from math import gcd,lcm
from sympy import Matrix, Rational
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--max-weight',type=int,default=32)
parser.add_argument('--output',type=Path,help='Optional full exact JSON certificate; not needed for reproduction.')
parser.add_argument('--summary',type=Path,help='Optional small Markdown dimension table.')
parser.add_argument('--verbose',action='store_true')
args=parser.parse_args()
KMAX=args.max_weight
names=[f'f{i}' for i in range(6)]+[f'g{i}' for i in range(8)]+['c']
ks=[4]*6+[6]*8+[3]
hs=[2*i-8 for i in range(6)]+[2*i-12 for i in range(8)]+[2]
@lru_cache(None)
def mons_from(n,k,h):
 if n==len(ks):return ((),) if k==h==0 else ()
 if k<0:return ()
 return tuple((e,)+m for e in range(k//ks[n]+1) for m in mons_from(n+1,k-e*ks[n],h-e*hs[n]))
def mons(k,h=0):return mons_from(0,k,h)
def derivative(m):
 out={}
 for j,e in enumerate(m):
  if not e or j in [5,14]:continue
  t=list(m);t[j]-=1
  if j==13:t[14]+=2;fac=8
  else:t[j+1]+=1;fac=(j+1) if j<6 else j-5
  t=tuple(t);out[t]=out.get(t,0)+e*fac
 return out
def normalized(v):
 den=lcm(*(int(x.q) for x in v));a=[int(x*den) for x in v];g=gcd(*a)
 a=[x//g for x in a]
 if next(x for x in a if x)<0:a=[-x for x in a]
 return Matrix(a)
def multiply(p,q):
 out={}
 for a,b in p.items():
  for c,d in q.items():
   e=tuple(x+y for x,y in zip(a,c));out[e]=out.get(e,0)+b*d
 return {a:b for a,b in out.items() if b}
def expr(p):
 terms=[]
 for m,v in sorted(p.items()):
  factors=[str(v)]+[f'{name}^{a}' if a!=1 else name for name,a in zip(names,m) if a]
  terms.append('*'.join(factors))
 return ' + '.join(terms).replace('+ -','- ')
def products(gens,k):
 weights=[g['weight'] for g in gens]
 out=[]
 def rec(start,left,idxs,p):
  if left==0:
   if len(idxs)>=2:out.append((idxs,p))
   return
  for i in range(start,len(gens)):
   if weights[i]<=left:rec(i,left-weights[i],idxs+(i,),multiply(p,gens[i]['poly']))
 rec(0,k,(),{(0,)*len(names):1})
 return out
def minimal_relation_spaces(result):
 """Compute I_k/(P_+ I)_k from the exact relation bases in the certificate.

 Multiplication by individual variables suffices: all lower-degree relation
 spaces, including their decomposable elements, have already been recorded.
 The input relation bases are computed over Q, not by modular rank estimates.
 """
 generators=result['generators']
 weights={g['name']:g['weight'] for g in generators}
 order={g['name']:i for i,g in enumerate(generators)}
 by_weight={}
 for rel in result['relations']:
  poly={tuple(sorted(mon,key=order.__getitem__)):int(coeff)
        for coeff,mon in rel['terms']}
  by_weight.setdefault(rel['weight'],[]).append((rel,poly))
 selected=[]
 for row in result['dimensions']:
  k=row['weight'];basis=by_weight.get(k,[])
  if not basis:
   row['minimal_relations']=0;continue
  decomposables=[]
  for name,weight in weights.items():
   for _,poly in by_weight.get(k-weight,[]):
    decomposables.append({tuple(sorted(mon+(name,),key=order.__getitem__)):coeff
                          for mon,coeff in poly.items()})
  polys=decomposables+[poly for _,poly in basis]
  monomials=sorted(set().union(*(p.keys() for p in polys)),
                   key=lambda mon:tuple(order[n] for n in mon))
  matrix=Matrix(len(monomials),len(polys),
                lambda i,j:polys[j].get(monomials[i],0))
  pivots=matrix.rref()[1]
  assert len(pivots)==len(basis), 'lower relations do not lie in the full relation space'
  indices=[j-len(decomposables) for j in pivots if j>=len(decomposables)]
  row['minimal_relations']=len(indices)
  selected.extend(basis[j][0] for j in indices)
 result['minimal_relations']=selected
 return result
report=[];gens=[];relations=[]
for k in range(1,KMAX+1):
 src=mons(k);dst=mons(k,2); dsti={m:i for i,m in enumerate(dst)}
 data={}
 for j,m in enumerate(src):
  for dm,c in derivative(m).items():data[(dsti[dm],j)]=c
 M=Matrix(len(dst),len(src),lambda i,j:data.get((i,j),0))
 ker=[normalized(v) for v in M.nullspace()]
 if not ker:
  report.append({'weight':k,'source':len(src),'target':len(dst),'dimension':0,'new_generators':0,'relations':0});continue
 ps=products(gens,k)
 P=Matrix(len(src),len(ps),lambda i,j:ps[j][1].get(src[i],0))
 # relation nullspace is the full relation space in this degree, not minimal relations.
 rels=P.nullspace()
 for r in rels:
  r=normalized(r)
  relations.append({'weight':k,'terms':[(int(r[i]),[gens[j]['name'] for j in ps[i][0]]) for i in range(len(ps)) if r[i]]})
 C=P.row_join(Matrix.hstack(*ker))
 piv=C.rref()[1]
 new=0
 for j in piv:
  if j<len(ps):continue
  v=ker[j-len(ps)]
  p={m:int(v[i]) for i,m in enumerate(src) if v[i]}
  gen={'name':f'F{k}_{new+1}','weight':k,'poly':p};gens.append(gen);new+=1
 report.append({'weight':k,'source':len(src),'target':len(dst),'dimension':len(ker),'new_generators':new,'relations':len(rels)})
 print(report[-1],flush=True)
 if args.verbose:
  for g in gens[-new:] if new else []:print(g['name'],expr(g['poly']),flush=True)
result={'variables':names,'weights':ks,'torus_weights':hs,'dimensions':report,'generators':[dict(name=g['name'],weight=g['weight'],terms=[(int(v),list(m)) for m,v in g['poly'].items()],expression=expr(g['poly'])) for g in gens],'relations':relations}
minimal_relation_spaces(result)
if args.output:
 args.output.parent.mkdir(parents=True,exist_ok=True)
 args.output.write_text(json.dumps(result,indent=2)+'\n')
if args.summary:
 lines=['# E14 bounded presentation', '', 'Exact rational linear algebra for the coefficient algebra identified with A(Gamma) by the period comparison theorem.', '', '| Weight | dim R_k | New generators | Relation-space dimension | Minimal relations |','| ---: | ---: | ---: | ---: | ---: |']
 lines += [f"| {r['weight']} | {r['dimension']} | {r['new_generators']} | {r['relations']} | {r['minimal_relations']} |" for r in report]
 lines += ['',f"Total indecomposable generators through weight {KMAX}: {len(gens)}.", f"Total minimal relations through weight {KMAX}: {len(result['minimal_relations'])}.", 'No claim of completeness above the stated weight.', 'Relation-space dimensions include multiples of lower-weight relations; minimal relations are computed modulo those multiples.']
 args.summary.parent.mkdir(parents=True,exist_ok=True)
 args.summary.write_text('\n'.join(lines)+'\n')
print(f'Total indecomposable generators through weight {KMAX}: {len(gens)}')
print(f"Total minimal relations through weight {KMAX}: {len(result['minimal_relations'])}")

