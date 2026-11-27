"""Compare native arithmetic against Python on every retained quotient word.

This checks exact equality of normal forms, generator reconstruction and all
retained pivots.  It neither replaces the independent QQ Groebner check nor
changes the characteristic-zero interpretation of the modular certificate.
"""
from pathlib import Path
from functools import lru_cache
import argparse
import hashlib
import json
import time

import sympy as sp
from compute_even_quotient import Quotient, source_generators, build_gb, enc, quotient_hilbert
from source_quotient_kernel import NativeQuotient, NativeRank


def run(args):
    started=time.monotonic()
    cert=json.loads(Path(args.input).read_text())
    assert cert['prefix']==4 and cert['complete']
    prime=cert['field_prime']
    assert sp.isprime(prime)
    for key,path in [('generators',args.generators),('module',args.module)]:
        assert hashlib.sha256(Path(path).read_bytes()).hexdigest()==cert['input_files'][key]
    gb,serial=build_gb(4,prime)
    assert serial==cert['QQ_groebner']
    pure,fast=Quotient(gb,prime),NativeQuotient(gb,prime,compact=args.compact)
    generators,binding=source_generators(args.generators,args.module,pure)
    fast_generators,fast_binding=source_generators(args.generators,args.module,fast)
    assert generators==fast_generators and binding==fast_binding==cert['input_binding']
    assert [g['word'] for g in generators]==cert['candidate_words']
    @lru_cache(None)
    def word_value(word):
        if not word:return {0:1}
        lower=word_value(word[1:]);g=generators[word[0]]['poly']
        p=pure.mul(g,lower);n=fast.mul(g,lower)
        assert p==n,('normal form mismatch',word)
        return p
    hilbert=quotient_hilbert(4)
    columns=0
    for row in cert['rows']:
        d,e=row['d'],row['e']
        assert row['expected']==row['rank_mod_p']==hilbert(d,e)
        assert len(row['basis_words'])==len(row['pivot_monomials'])==row['expected']
        rank=NativeRank(prime)
        for word,pivot in zip(row['basis_words'],row['pivot_monomials']):
            assert all(isinstance(i,int) and 0<=i<len(generators) for i in word)
            assert sum(generators[i]['d'] for i in word)==d
            assert sum(generators[i]['e'] for i in word)==e
            value=word_value(tuple(word))
            assert rank.insert(value)==enc(tuple(pivot)),('pivot mismatch',d,e,word)
            columns+=1
        assert len(rank.rows)==row['expected']
    result={'schema':'e14-native-python-quotient-comparison-v1',
            'field_prime':prime,'max_weight':cert['max_weight'],'blocks':len(cert['rows']),
            'columns':columns,'normal_forms_compared':word_value.cache_info().currsize-1,
            'input_sha256':hashlib.sha256(Path(args.input).read_bytes()).hexdigest(),
            'all_normal_forms_equal':True,'all_pivots_equal':True,
            'compact_storage':args.compact,
            'seconds':round(time.monotonic()-started,3)}
    if args.output:Path(args.output).write_text(json.dumps(result,indent=2)+'\n')
    print(result,flush=True)
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--input',required=True)
    parser.add_argument('--generators',required=True)
    parser.add_argument('--module',required=True)
    parser.add_argument('--output')
    parser.add_argument('--compact',action='store_true')
    run(parser.parse_args())
