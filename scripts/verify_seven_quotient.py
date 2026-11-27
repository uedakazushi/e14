"""Check the saved seven-quotient bases by independent augmented minors.

Use the reference Python normal-form arithmetic and NumPy row elimination,
independently of native quotient/rank selection.  In each bidegree, concatenate
the saved ideal products and quotient words.  Their saved source pivots give a
square minor of size dim(A4).  Its nonzero determinant certifies both the ideal
rank and quotient independence against the characteristic-zero Hilbert bounds.
"""
from pathlib import Path
from functools import lru_cache
import argparse
import hashlib
import json
import time

import numpy as np
import sympy as sp
from compute_even_quotient import (
    Quotient, build_gb, enc, quotient_hilbert, source_generators, variables,
)
from verify_source_quotient import seven_source_equations


def determinant_mod(matrix, prime):
    a=np.array(matrix,dtype=np.int64)
    det=1
    for j in range(len(a)):
        nonzero=np.flatnonzero(a[j:,j])
        assert len(nonzero),('singular augmented minor',j,len(a))
        r=j+int(nonzero[0])
        if r!=j:
            a[[j,r]]=a[[r,j]];det=-det
        pivot=int(a[j,j]);det=det*pivot%prime
        if j+1<len(a):
            factor=a[j+1:,j]*pow(pivot,-1,prime)%prime
            a[j+1:,j:]=(a[j+1:,j:]-factor[:,None]*a[j,j:])%prime
    return det%prime


def verify(args):
    started=time.monotonic()
    four_path,seven_path=Path(args.input_four),Path(args.certificate)
    four=json.loads(four_path.read_text());seven=json.loads(seven_path.read_text())
    assert four['complete'] and seven['complete']
    assert four['prefix']==4 and seven['prefix']==7
    assert seven['input_four_sha256']==hashlib.sha256(four_path.read_bytes()).hexdigest()
    prime=four['field_prime']
    assert prime==seven['field_prime'] and sp.isprime(prime) and prime<2**31
    assert 0<seven['max_weight']<=four['max_weight']<=136
    assert seven['max_total']==four['max_total'] and 1<=four['max_total']<=34
    for key,path in [('generators',args.generators),('module',args.module)]:
        digest=hashlib.sha256(Path(path).read_bytes()).hexdigest()
        assert digest==four['input_files'][key]==seven['input_files'][key]
    gb,serial=build_gb(4,prime)
    assert serial==four['QQ_groebner']
    ring=Quotient(gb,prime)
    candidates,binding=source_generators(args.generators,args.module,ring)
    assert binding==four['input_binding']==seven['input_binding']
    assert [g['word'] for g in candidates]==four['candidate_words']==seven['candidate_words']
    extra={}
    specs={4:(2,1),5:(1,2),6:(1,3)}
    for i,f in enumerate(seven_source_equations()):
        if i<4:continue
        poly=sp.Poly(f,*variables,domain=sp.QQ)
        extra[i]=ring.normal({enc(m):int(c.p)*pow(int(c.q),-1,prime)%prime for m,c in poly.terms()})
    @lru_cache(None)
    def evaluate(word):
        if not word:return {0:1}
        return ring.mul(candidates[word[0]]['poly'],evaluate(word[1:]))
    def check_word(word,d,e):
        assert all(isinstance(i,int) and 0<=i<len(candidates) for i in word)
        assert sum(candidates[i]['d'] for i in word)==d
        assert sum(candidates[i]['e'] for i in word)==e
    points=sorted([(d,e) for d in range(seven['max_weight']//4+1)
                   for e in range(seven['max_weight']//6+1)
                   if 0<4*d+6*e<=seven['max_weight'] and d+e<=seven['max_total']],
                  key=lambda pair:(4*pair[0]+6*pair[1],pair[0]))
    assert [(r['d'],r['e']) for r in seven['rows']]==points
    h4,h7=quotient_hilbert(4),quotient_hilbert(7)
    audited=[]
    for row in seven['rows']:
        d,e=row['d'],row['e'];dim4,dim7=h4(d,e),h7(d,e);dim_ideal=dim4-dim7
        assert row['four_dimension']==dim4
        assert row['ideal_dimension']==row['ideal_rank_mod_p']==dim_ideal
        assert row['expected']==row['quotient_rank_mod_p']==dim7
        assert len(row['ideal_basis_products'])==len(row['ideal_pivot_monomials'])==dim_ideal
        assert len(row['basis_words'])==len(row['quotient_pivot_monomials'])==dim7
        columns=[]
        for product in row['ideal_basis_products']:
            i=product['source_equation_index'];assert i in specs
            word=tuple(product['coefficient_word']);a,b=specs[i]
            check_word(word,d-a,e-b)
            columns.append(ring.mul(extra[i],evaluate(word)))
        for word in row['basis_words']:
            check_word(word,d,e);columns.append(evaluate(tuple(word)))
        pivots=[enc(tuple(m)) for m in row['ideal_pivot_monomials']+row['quotient_pivot_monomials']]
        assert len(set(pivots))==dim4
        minor=[[col.get(m,0) for col in columns] for m in pivots]
        determinant=determinant_mod(minor,prime) if dim4 else 1
        assert determinant!=0
        audited.append({'d':d,'e':e,'four_dimension':dim4,'ideal_dimension':dim_ideal,
                        'quotient_dimension':dim7,'determinant_mod_prime':determinant})
        if row['k']>=72:
            print({'phase':'augmented_minor','k':row['k'],'d':d,'e':e,'size':dim4,
                   'seconds':round(time.monotonic()-started,3)},flush=True)
    result={'schema':'e14-seven-quotient-augmented-minors-v1','status':'PASS',
            'field_prime':prime,'max_weight':seven['max_weight'],'max_total':seven['max_total'],
            'saved_blocks':len(audited),'all_augmented_minors_nonzero':True,
            'four_dimension_including_unit':1+sum(r['four_dimension'] for r in audited),
            'quotient_dimension_including_unit':1+sum(r['quotient_dimension'] for r in audited),
            'ideal_dimension':sum(r['ideal_dimension'] for r in audited),
            'certificate_sha256':hashlib.sha256(seven_path.read_bytes()).hexdigest(),
            'arithmetic_backend':'python-reference','rank_backend':'numpy-row-elimination',
            'minor_determinants':audited,'seconds':round(time.monotonic()-started,3)}
    Path(args.output).write_text(json.dumps(result,indent=2)+'\n')
    print({k:v for k,v in result.items() if k!='minor_determinants'},flush=True)
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input-four',required=True)
    parser.add_argument('--certificate',required=True)
    parser.add_argument('--generators',required=True)
    parser.add_argument('--module',required=True)
    parser.add_argument('--output',required=True)
    verify(parser.parse_args())
