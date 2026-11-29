#!/usr/bin/env python3
"""Exact rational finite indecomposable calculation for E7 restrictions.

Input: the current source certificate containing 232 E6 polynomials.  This script sets c=0,
then calculates the exact polynomial spans of decomposables through the largest
weight of a surviving source generator.  Global completeness relies separately
on the proved restriction-surjectivity theorem and the 153-generator theorem
for the even E6 ring: its 24 additional odd-pair products vanish at c=0.
The all-weight odd E6 generation theorem is not required or checked here.
"""
import argparse
import gzip
import hashlib
import json
import time
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / 'certificates/inputs/generators.json.gz'
OUTPUT = ROOT / 'build/e7/minimal-generators.json'


def packed(exponents):
    return sum(e << (4*i) for i,e in enumerate(exponents))


def unpacked(mon):
    return [(mon >> (4*i)) & 15 for i in range(14)]


def poly_mul(p,q):
    out=defaultdict(int)
    for x,a in p.items():
        for y,b in q.items():
            out[x+y]+=a*b
    return {x:a for x,a in out.items() if a}


def subtract_multiple(p,q,c):
    for x,a in q.items():
        z=p.get(x,0)-c*a
        if z:
            p[x]=z
        else:
            p.pop(x,None)


def expr_mul_generator(expr,g):
    return tuple(sorted(expr+(g,)))


class Echelon:
    def __init__(self):
        self.rows={}
        self.original=[]

    def insert(self,poly,expression):
        p={m:Q(c) for m,c in poly.items()}
        e={expression:Q(1)}
        while p:
            pivot=min(p)
            if pivot in self.rows:
                row,rexpr=self.rows[pivot]
                factor=p[pivot]
                subtract_multiple(p,row,factor)
                subtract_multiple(e,rexpr,factor)
            else:
                factor=p[pivot]
                p={m:c/factor for m,c in p.items()}
                e={m:c/factor for m,c in e.items()}
                self.rows[pivot]=(p,e)
                self.original.append((poly,expression))
                return True,None
        return False,e


@lru_cache(None)
def sym_char(n,degree):
    dp=[Counter() for _ in range(degree+1)]
    dp[0][0]=1
    for w in range(-n,n+1,2):
        for d in range(1,degree+1):
            for old,c in tuple(dp[d-1].items()):
                dp[d][old+w]+=c
    return dict(dp[degree])


def expected_bigraded(a,b):
    c=Counter()
    for x,m in sym_char(5,a).items():
        for y,n in sym_char(7,b).items():
            c[x+y]+=m*n
    h=3*a+5*b
    return c[h]-c[h+2]


def derivative(poly):
    out=defaultdict(int)
    for mon,c in poly.items():
        for i in range(14):
            exponent=(mon>>(4*i))&15
            if not exponent or i in (5,13):
                continue
            coeff=i+1 if i<6 else i-5
            target=mon-(1<<(4*i))+(1<<(4*(i+1)))
            out[target]+=c*exponent*coeff
    return {m:c for m,c in out.items() if c}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',type=Path,default=INPUT)
    parser.add_argument('--output',type=Path,default=OUTPUT)
    args=parser.parse_args()
    started=time.time()
    raw=args.input.read_bytes()
    source=json.loads(gzip.decompress(raw))
    manifest=json.loads((ROOT/'certificates/manifest.json').read_text())
    binding=next(a for a in manifest['artifacts'] if a['archive']=='inputs/generators.json.gz')
    assert hashlib.sha256(raw).hexdigest()==binding['compressed_sha256'],'Source input hash does not match the current manifest.'
    assert source['variables']==['f'+str(i) for i in range(6)]+['g'+str(i) for i in range(8)]+['c']
    by_weight=defaultdict(list)
    all_restrictions={}
    bidegrees={}
    names={}
    for i,g in enumerate(source['generators']):
        terms=[(c,e[:-1]) for c,e in g['terms'] if not e[-1]]
        if not terms:
            continue
        assert g['weight']%2==0
        poly={packed(e):c for c,e in terms}
        assert len(poly)==len(terms),('duplicate source monomial',g['name'])
        assert not derivative(poly),g['name']
        bis={(sum(e[:6]),sum(e[6:])) for c,e in terms}
        assert len(bis)==1
        bi=next(iter(bis))
        assert all(4*sum(e[:6])+6*sum(e[6:])==g['weight'] for c,e in terms)
        assert all(sum((j-4)*e[j] for j in range(6))+sum((j-6)*e[6+j] for j in range(8))==0 for c,e in terms)
        by_weight[g['weight']].append(i)
        all_restrictions[i]=poly
        bidegrees[i]=bi
        names[i]=g['name']
    bound=max(by_weight)
    assert bound//4<16, 'Four-bit exponent encoding requires all total polynomial degrees below 16.'
    bases={0:{(0,0):[({0:1},())]}}
    selected=[]
    relations=[]
    low_relations=Echelon()
    records=[]
    for weight in range(2,bound+1,2):
        spaces=defaultdict(Echelon)
        for gi in selected:
            gw=source['generators'][gi]['weight']
            if gw>=weight:
                continue
            a,b=bidegrees[gi]
            for (c,d),basis in bases.get(weight-gw,{}).items():
                for poly,expression in basis:
                    pp=poly_mul(all_restrictions[gi],poly)
                    ee=expr_mul_generator(expression,gi)
                    independent,relation=spaces[a+c,b+d].insert(pp,ee)
                    if weight==28 and not independent and relation:
                        low_relations.insert(relation,())
        decomposable=sum(len(s.rows) for s in spaces.values())
        selected_here=[]
        for gi in by_weight.get(weight,[]):
            independent,rel=spaces[bidegrees[gi]].insert(all_restrictions[gi],(gi,))
            if independent:
                selected.append(gi)
                selected_here.append(gi)
            else:
                assert rel.get((gi,))==1
                assert all(m==(gi,) or all(j in selected for j in m) for m in rel)
                relations.append({'source':names[gi], 'relation':[
                    {'coefficient':[v.numerator,v.denominator], 'monomial':[names[j] for j in m]}
                    for m,v in sorted(rel.items())
                ]})
        bases[weight]={bi:s.original for bi,s in spaces.items() if s.rows}
        actual=sum(len(s.rows) for s in spaces.values())
        expected=0
        bigraded=[]
        for b in range(weight//6+1):
            if (weight-6*b)%4:
                continue
            a=(weight-6*b)//4
            e=expected_bigraded(a,b)
            r=len(spaces[a,b].rows)
            assert r==e,('dimension mismatch',weight,a,b,r,e)
            expected+=e
            if e:
                bigraded.append({'a':a,'b':b,'dimension':e,'decomposable_dimension':e-sum(bidegrees[gi]==(a,b) for gi in selected_here)})
        record={'weight':weight,'dimension':actual,'character_dimension':expected,'decomposable_dimension':decomposable,'indecomposable_dimension':len(selected_here),'selected':[names[gi] for gi in selected_here],'bigraded':bigraded}
        records.append(record)
        print(json.dumps({k:v for k,v in record.items() if k!='bigraded'})+' elapsed=%.3f'%(time.time()-started),flush=True)

    small_relations=[[
        {'coefficient':[v.numerator,v.denominator], 'monomial':[names[j] for j in m]}
        for m,v in sorted(rel.items())
    ] for rel,expression in low_relations.original]

    # Verify every dependency independently by exact polynomial expansion.
    all_by_name={names[gi]:p for gi,p in all_restrictions.items()}
    verified=0
    for rel in relations+[{'source':'weight-28 relation','relation':r} for r in small_relations]:
        total={}
        for term in rel['relation']:
            p={0:1}
            for name in term['monomial']:
                p=poly_mul(p,all_by_name[name])
            coeff=Q(*term['coefficient'])
            subtract_multiple(total,p,-coeff)
        assert not total,rel['source']
        verified+=1

    # The source polynomial algebra has no relations below weight 28 and exactly
    # two at weight 28; this is a separate dimension check of the selected inputs.
    polynomial_dimensions=[0]*29
    polynomial_dimensions[0]=1
    for gi in selected:
        w=source['generators'][gi]['weight']
        for k in range(w,29):
            polynomial_dimensions[k]+=polynomial_dimensions[k-w]
    for record in records:
        k=record['weight']
        if k<28:
            assert polynomial_dimensions[k]==record['dimension']
        elif k==28:
            assert polynomial_dimensions[k]-record['dimension']==len(small_relations)==2

    expected_distribution={8:1,10:1,12:2,14:2,16:3,18:4,20:5,22:6,24:5,26:6,28:6,30:5,32:5,34:4,36:4,38:3,40:3,42:2,44:1,46:1}
    distribution=dict(sorted(Counter(source['generators'][gi]['weight'] for gi in selected).items()))
    assert distribution==expected_distribution
    assert len(relations)==60

    certificate={
        'date':'2026-11-30',
        'method':'Exact QQ sparse Gaussian elimination of coefficient polynomials, independently checked against sl2 characters at every bidegree through the source generator bound; all redundant generator identities independently expanded over QQ.',
        'scope':'Global generation uses the proved all-weight E6→E7 restriction surjectivity and the 153-generator theorem for the even E6 ring; its 24 additional odd-pair products vanish at c=0. This script minimizes the remaining 129 source polynomials over QQ. It does not recheck E6 all-generation certificates and does not require the all-weight odd E6 generation theorem.',
        'source_gzip_sha256':hashlib.sha256(raw).hexdigest(),
        'source_generators':len(source['generators']),
        'surviving_source_generators':len(all_restrictions),
        'max_source_weight':bound,
        'number_minimal_generators':len(selected),
        'max_minimal_weight':max(source['generators'][gi]['weight'] for gi in selected),
        'selected_source_names':[names[gi] for gi in selected],
        'variables':['a'+str(i) for i in range(6)]+['b'+str(i) for i in range(8)],
        'hodge_weights':[4]*6+[6]*8,
        'torus_weights':list(range(-4,2))+list(range(-6,2)),
        'selected_generators':[
            {'source_name':names[gi], 'weight':source['generators'][gi]['weight'],
             'bidegree':list(bidegrees[gi]),
             'terms':[[c,unpacked(mon)] for mon,c in sorted(all_restrictions[gi].items())]}
            for gi in selected
        ],
        'weight_distribution':distribution,
        'records':records,
        'redundant_generator_identities':relations,
        'redundant_generator_identity_checks':len(relations),
        'first_relation_weight':28,
        'first_relation_dimension':len(small_relations),
        'first_relations':small_relations,
        'exact_identity_checks':verified,
    }
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(certificate,indent=2)+'\n')
    print(json.dumps({k:certificate[k] for k in ['number_minimal_generators','max_minimal_weight','weight_distribution','exact_identity_checks']},indent=2))
    print('Elapsed seconds:',time.time()-started)
    print(args.output)


if __name__=='__main__':
    main()
