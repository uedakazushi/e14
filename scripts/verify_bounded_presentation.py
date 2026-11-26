#!/usr/bin/env python3
"""Verify a bounded E14 presentation independently in the T chart over QQ.

Input is exact JSON from compute_invariants.py.  All generator memberships,
product-span dimensions, polynomial relations, full relation-space bases,
and minimal relations modulo P_+ I are checked.  This verifies the stated
finite weight range, not a complete finite presentation in every degree.
"""
from pathlib import Path
import argparse,json
from collections import defaultdict
from functools import lru_cache
from sympy import Matrix
from sympy.polys.matrices import DomainMatrix
from compute_boundary_module import as_t,mul,monomials,pivots,hilbert,derivative

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--invariants',required=True,type=Path)
parser.add_argument('--output',type=Path,help='Optional small exact rank summary.')
args=parser.parse_args()
data=json.loads(args.invariants.read_text())
gens=data['generators'];idx={g['name']:i for i,g in enumerate(gens)}
weights=[g['weight'] for g in gens];gpolys=[as_t(g['terms']) for g in gens]
K=max(row['weight'] for row in data['dimensions'])
assert [row['weight'] for row in data['dimensions']]==list(range(1,K+1))
ks=[4]*6+[6]*8+[3]
hs=[i-4 for i in range(6)]+[j-6 for j in range(8)]+[1]

for g in gens:
    q=defaultdict(int)
    for coeff,exps in g['terms']:
        assert len(exps)==15 and all(isinstance(e,int) and e>=0 for e in exps)
        assert isinstance(coeff,int)
        assert sum(e*w for e,w in zip(exps,ks))==g['weight']
        assert sum(e*w for e,w in zip(exps,hs))==0
        for m,c in derivative(exps).items():q[m]+=coeff*c
    assert all(c==0 for c in q.values())

@lru_cache(None)
def genmonoms(k,start=0):
    if k==0:return ((),)
    return tuple((j,)+tail for j in range(start,len(gens)) if weights[j]<=k
                 for tail in genmonoms(k-weights[j],j))

@lru_cache(None)
def evaluate(mon):
    if not mon:return {(0,)*13:1}
    return mul(gpolys[mon[0]],evaluate(mon[1:]))

def read_relation(r):
    p=defaultdict(int)
    for coeff,names in r['terms']:
        p[tuple(sorted(idx[n] for n in names))]+=coeff
    return {m:c for m,c in p.items() if c}

rels=defaultdict(list);chosen=defaultdict(list)
for r in data['relations']:rels[r['weight']].append(read_relation(r))
for r in data['minimal_relations']:chosen[r['weight']].append(read_relation(r))

def rank(ps,mons=None):
    if not ps:return 0
    if mons is None:mons=sorted(set(m for p in ps for m in p))
    mat=Matrix(len(mons),len(ps),lambda i,j:ps[j].get(mons[i],0))
    return len(DomainMatrix.from_Matrix(mat).to_field().rref()[1])

hr=hilbert(K);rows=[]
for k in range(1,K+1):
    mons=genmonoms(k)
    # Rank is evaluated in the independent T chart, rather than original B matrices.
    assert rank([evaluate(m) for m in mons],monomials(k))==hr[k],('spanning',k)
    for rel in rels[k]:
        value=defaultdict(int)
        for mon,c in rel.items():
            for e,a in evaluate(mon).items():value[e]+=c*a
        assert all(c==0 for c in value.values()),('relation identity',k)
    assert rank(rels[k])==len(rels[k])==len(mons)-hr[k],('full relation basis',k)
    lower=[]
    for j,w in enumerate(weights):
        for rel in rels[k-w]:
            lower.append({tuple(sorted(m+(j,))):c for m,c in rel.items()})
    r=rank(lower)
    assert rank(lower+rels[k])==len(rels[k])
    assert rank(lower+chosen[k])==len(rels[k])
    minimal=len(rels[k])-r
    assert minimal==len(chosen[k])==data['dimensions'][k-1]['minimal_relations']
    rows.append({'weight':k,'dim_P':len(mons),'dim_R':hr[k],
                 'dim_I':len(rels[k]),'dim_PplusI':r,'minimal_relations':minimal})
    if mons:print(rows[-1],flush=True)
result={'status':'PASS','field':'QQ','weight_bound':K,'generators':len(gens),
        'full_relation_basis_size':sum(r['dim_I'] for r in rows),
        'minimal_relations':sum(r['minimal_relations'] for r in rows),'rows':rows}
if args.output:
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(result,indent=2)+'\n')
print({k:v for k,v in result.items() if k!='rows'},flush=True)

