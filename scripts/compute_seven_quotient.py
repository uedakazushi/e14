"""Select actual QQ-liftable bases for A/(f1,...,f7) using certified A4 words.

All polynomial arithmetic is the reduction of the monic QQ source Groebner
basis.  Modular ranks are lower bounds for rational ranks.  The Hilbert
dimensions of A4, A7, and their kernel provide independent upper bounds.
No seven-equation source Groebner basis is used.
All columns are projected onto the already certified A4 pivot coordinates.
Replaying every A4 word proves that this projection is faithful on each
bidegree.  The saved augmented minors remain source-coordinate minors.
"""
from pathlib import Path
from functools import lru_cache
import argparse
import hashlib
import json
import time

import sympy as sp
from compute_even_quotient import (
    Quotient, Rank, source_generators, build_gb, quotient_hilbert,
    enc, dec, variables,
)
from verify_source_quotient import seven_source_equations

def run(args):
    started=time.monotonic()
    input_path=Path(args.input_four)
    cert=json.loads(input_path.read_text())
    assert cert['prefix']==4 and cert['complete']
    assert 0<args.max_weight<=cert['max_weight']<=136
    assert 0<cert['max_total']<64
    prime=cert['field_prime']
    assert sp.isprime(prime)
    gb,serial=build_gb(4,prime)
    assert serial==cert['QQ_groebner']
    quotient_class,rank_class=Quotient,Rank
    if getattr(args,'native',False):
        from source_quotient_kernel import NativeQuotient, NativeRank
        quotient_class,rank_class=NativeQuotient,NativeRank
    compact=getattr(args,'compact',False)
    assert not compact or getattr(args,'native',False)
    ring=quotient_class(gb,prime,compact=True) if compact else quotient_class(gb,prime)
    for key,path in [('generators',args.generators),('module',args.module)]:
        assert hashlib.sha256(Path(path).read_bytes()).hexdigest()==cert['input_files'][key]
    gens,binding=source_generators(args.generators,args.module,ring)
    assert binding==cert['input_binding']
    assert [g['word'] for g in gens]==cert['candidate_words']
    extra=[]
    equations=seven_source_equations()
    for i,(d,e) in enumerate([(2,1),(1,2),(1,3)],4):
        poly=sp.Poly(equations[i],*variables,domain=sp.QQ)
        reduced=ring.normal({enc(m):int(c.p)*pow(int(c.q),-1,prime)%prime for m,c in poly.terms()})
        extra.append({'index':i,'d':d,'e':e,'poly':reduced})
    h4,h7=quotient_hilbert(4),quotient_hilbert(7)
    four={(0,0):[()]}
    four_pivots={}
    points=[]
    for row in cert['rows']:
        if row['k']>args.max_weight:continue
        d,e=row['d'],row['e']
        assert row['expected']==row['rank_mod_p']==h4(d,e)==len(row['basis_words'])
        for word in row['basis_words']:
            assert all(isinstance(i,int) and 0<=i<len(gens) for i in word)
            assert sum(gens[i]['d'] for i in word)==d
            assert sum(gens[i]['e'] for i in word)==e
        four[d,e]=[tuple(w) for w in row['basis_words']]
        four_pivots[d,e]=[enc(tuple(m)) for m in row['pivot_monomials']]
        assert len(four_pivots[d,e])==len(four[d,e])
        points.append((d,e))
    expected_points=sorted(
        [(d,e) for d in range(args.max_weight//4+1)
         for e in range(args.max_weight//6+1)
         if 0<4*d+6*e<=args.max_weight and d+e<=cert['max_total']],
        key=lambda point:(4*point[0]+6*point[1],point[0]))
    assert points==expected_points
    @lru_cache(None)
    def word_value(word):
        if not word:return {0:1}
        return ring.mul(gens[word[0]]['poly'],word_value(word[1:]))
    rows=[]
    output={
        'schema':'e14-seven-regular-source-quotient-from-four-v1',
        'field_prime':prime,'prefix':7,'source_groebner_prefix':4,
        'max_weight':args.max_weight,'max_total':cert['max_total'],
        'input_four_sha256':hashlib.sha256(input_path.read_bytes()).hexdigest(),
        'input_binding':binding,'input_files':cert['input_files'],
        'candidate_words':cert['candidate_words'],'rows':rows,
        'complete':False,'global_generation_proved':False,
        'arithmetic_backend':'native-exact' if getattr(args,'native',False) else 'python-reference',
        'source_coordinates':'certified-four-pivots',
    }
    for d,e in points:
        block_start=time.monotonic()
        dim4,dim7=h4(d,e),h7(d,e)
        dim_ideal=dim4-dim7
        assert 0<=dim_ideal<=dim4
        projection=frozenset(four_pivots[d,e])
        assert len(projection)==dim4
        def project(poly):
            return {m:c for m,c in poly.items() if m in projection}
        # Replay every retained four-equation column, independently of the
        # input's claimed rank.  The actual QQ-liftable word values are used.
        four_rank=rank_class(prime)
        for word,pivot in zip(four[d,e],four_pivots[d,e]):
            assert four_rank.insert(project(word_value(word)))==pivot
        assert len(four_rank.rows)==dim4
        del four_rank
        rank=rank_class(prime)
        ideal_basis=[];ideal_pivots=[];ideal_tested=0
        for f in extra:
            if len(ideal_basis)==dim_ideal:break
            lower=(d-f['d'],e-f['e'])
            for word in four.get(lower,[]):
                column=ring.mul(f['poly'],word_value(word))
                ideal_tested+=1
                pivot=rank.insert(project(column))
                if pivot is not None:
                    ideal_basis.append({'source_equation_index':f['index'],'coefficient_word':list(word)})
                    ideal_pivots.append(dec(pivot))
                    assert len(ideal_basis)<=dim_ideal
                if len(ideal_basis)==dim_ideal:break
        assert len(ideal_basis)==dim_ideal,('ideal rank deficit',d,e,len(ideal_basis),dim_ideal)
        selected=[];pivots=[];tested=0;source_terms=0
        for word in four[d,e]:
            if len(selected)==dim7:break
            column=word_value(word)
            tested+=1
            pivot=rank.insert(project(column))
            if pivot is not None:
                selected.append(list(word));pivots.append(dec(pivot));source_terms+=len(column)
        assert len(selected)==dim7,('quotient rank deficit',d,e,len(selected),dim7)
        assert len(rank.rows)==dim4
        row={'d':d,'e':e,'k':4*d+6*e,'four_dimension':dim4,'four_rank_replayed':dim4,
             'ideal_dimension':dim_ideal,'ideal_rank_mod_p':len(ideal_basis),
             'expected':dim7,'quotient_rank_mod_p':len(selected),
             'ideal_products_tested':ideal_tested,'quotient_words_tested':tested,
             'basis_source_terms':source_terms,'seconds':round(time.monotonic()-block_start,3),
             'ideal_basis_products':ideal_basis,'ideal_pivot_monomials':ideal_pivots,
             'basis_words':selected,'quotient_pivot_monomials':pivots}
        rows.append(row)
        print({k:v for k,v in row.items() if k not in ('basis_words','quotient_pivot_monomials','ideal_basis_products','ideal_pivot_monomials')},flush=True)
        output['seconds']=round(time.monotonic()-started,3)
        Path(args.output).write_text(json.dumps(output,indent=2)+'\n')
    output['complete']=True
    output['global_generation_proved']=args.max_weight==136 and cert['max_total']>=29
    output['total_four_dimension']=1+sum(r['four_dimension'] for r in rows)
    output['total_quotient_dimension']=1+sum(r['expected'] for r in rows)
    output['total_ideal_dimension']=sum(r['ideal_dimension'] for r in rows)
    output['word_cache_count']=word_value.cache_info().currsize
    output['seconds']=round(time.monotonic()-started,3)
    Path(args.output).write_text(json.dumps(output,indent=2)+'\n')
    print({'phase':'done','complete':True,'blocks':len(rows),'quotient_dimension_including_unit':output['total_quotient_dimension'],'seconds':output['seconds']},flush=True)
    return output

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--input-four',required=True)
    parser.add_argument('--generators',required=True)
    parser.add_argument('--module',required=True)
    parser.add_argument('--output',required=True)
    parser.add_argument('--max-weight',type=int,default=72)
    parser.add_argument('--native',action='store_true',help='optional exact C++17 accelerator')
    parser.add_argument('--compact',action='store_true',help='use compact native polynomial storage; requires --native')
    run(parser.parse_args())
