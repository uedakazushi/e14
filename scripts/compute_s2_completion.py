#!/usr/bin/env python3
"""Exact first (n,q5)-socle completion, bounded in weight.

The manuscript proves R=Cstar[n^-1] intersect Cstar[q5^-1].  This script
computes {f in R: n*f and q5*f lie in Cstar}; it does not infer full
normalization from the bounded result.  No saved coefficient inputs.
"""
import argparse
import json
from pathlib import Path
from time import monotonic

import sympy as sp

from compute_boundary_module import W, mul
from compute_even_module import KernelCoordinates
from compute_finite_base_relations import reverse_sparse_rank
from compute_normalization_steps import (
    FiniteBase, combination, named_low_forms, rref_columns,
)


class TwoChartBase(FiniteBase):
    def __init__(self):
        super().__init__()
        a, b = sp.symbols('a0:6'), sp.symbols('b0:7')
        names = {16-3*i:a[i] for i in range(6)}
        names.update({24-3*j:b[j] for j in range(7)})
        variables = [names[w] for w in W]
        def polynomial(expression):
            return {m:sp.QQ.convert(c) for m,c in
                    sp.Poly(expression,*variables,domain=sp.QQ).terms()}
        H = 28*a[1]+3*a[3]*b[6]-2*a[4]*b[5]+2*a[5]*b[4]
        D16 = (3*a[3]**2*a[4]**2-8*a[2]*a[4]**3-10*a[3]**3*a[5]
               +30*a[2]*a[3]*a[4]*a[5]-25*a[2]**2*a[5]**2)
        extra = [
            ('L26',26,8*a[4]*D16),
            ('T30',30,D16*(42*a[4]**2-35*a[3]*a[5]+25*a[5]**2*b[6])),
            ('F32',32,16*H**2*b[6]),
            ('X30',30,8*H**2*a[4]),
            ('X46',46,32*H**3*a[3]),
            ('Y48',48,32*H**3*b[5]),
        ]
        for name in ['U14','V14']:
            self.forms.append({'name':name,'weight':14,'poly':named_low_forms()[name]})
        self.forms += [{'name':name,'weight':weight,'poly':polynomial(expression)}
                       for name,weight,expression in extra]
        self.forms.sort(key=lambda f:(f['weight'],f['name']))
        self.degrees = [self.degree(f['poly']) for f in self.forms]
        self.n = polynomial(25*a[5]**2*D16)
        self.q5 = polynomial(560*H)
        assert len(self.forms)==50
        assert self.degree(self.n)==6 and self.degree(self.q5)==1


def tagged(polynomial,side):
    return {(side,)+m:c for m,c in polynomial.items()}


def compute(maximum):
    base = TwoChartBase()
    rows, bases = [], []
    for weight in range(8,maximum+1):
        kernel = KernelCoordinates(weight)
        blocks, weight_basis = [], []
        for degree,block in sorted(kernel.blocks.items()):
            sources, polynomials = [], []
            for j in range(len(block['free'])):
                source,polynomial = kernel.generator(degree,j)
                sources.append({tuple(m):sp.QQ(c) for c,m in source})
                polynomials.append(polynomial)
            n_mons = base.monomials(weight+24,degree+6)
            q_mons = base.monomials(weight+13,degree+1)
            n_cols = [base.value(m) for m in n_mons]
            q_cols = [base.value(m) for m in q_mons]
            columns = [tagged(p,0) for p in n_cols]+[tagged(p,1) for p in q_cols]
            targets = [tagged(mul(base.n,p),0)|tagged(mul(base.q5,p),1)
                       for p in polynomials]
            reduced,pivots,shape = rref_columns(columns+targets)
            pivot_set=set(pivots)
            base_rank=sum(j<len(columns) for j in pivots)
            assert reverse_sparse_rank(columns)==base_rank
            assert reverse_sparse_rank(columns+targets)==len(pivots)
            count=0
            for j in range(len(polynomials)):
                target_column=len(columns)+j
                if target_column in pivot_set:continue
                coefficients=[sp.QQ.zero]*len(polynomials)
                coefficients[j]=sp.QQ.one
                nc,qc=[],[]
                for i,pivot in enumerate(pivots):
                    coefficient=reduced.get(i,{}).get(target_column,sp.QQ.zero)
                    if not coefficient:continue
                    if pivot>=len(columns):
                        coefficients[pivot-len(columns)]-=coefficient
                    elif pivot<len(n_cols):nc.append((coefficient,n_mons[pivot]))
                    else:qc.append((coefficient,q_mons[pivot-len(n_cols)]))
                polynomial=combination(polynomials,coefficients)
                source=combination(sources,coefficients)
                assert mul(base.n,polynomial)==combination(
                    [base.value(m) for c,m in nc],[c for c,m in nc])
                assert mul(base.q5,polynomial)==combination(
                    [base.value(m) for c,m in qc],[c for c,m in qc])
                weight_basis.append({'name':f'S2DIV{weight}_{len(weight_basis)+1}',
                    'weight':weight,'degree':degree,'poly':polynomial,
                    'source_terms':[[str(c),list(m)] for m,c in sorted(source.items())],
                    'n_certificate':base.certificate(nc),
                    'q5_certificate':base.certificate(qc)})
                count+=1
            old=[base.value(m) for m in base.monomials(weight,degree)]
            rank=reverse_sparse_rank(old)
            assert reverse_sparse_rank(old+[f['poly'] for f in weight_basis
                                           if f['degree']==degree])==count
            blocks.append({'degree':degree,'R_dimension':len(polynomials),
                           'base_dimension':rank,'completion_dimension':count,
                           'numerator_columns':len(columns),
                           'numerator_rank':base_rank,'combined_rank':len(pivots),
                           'matrix_shape':shape})
        row={'weight':weight,'R_dimension':kernel.dimension,
             'base_dimension':sum(b['base_dimension'] for b in blocks),
             'completion_dimension':len(weight_basis),'blocks':blocks}
        rows.append(row)
        bases.extend({k:v for k,v in f.items() if k!='poly'} for f in weight_basis)
        print(json.dumps({k:v for k,v in row.items() if k!='blocks'}),flush=True)
    return {'status':'PASS','field':'QQ','maximum_weight':maximum,
            'scope':'First (n,q5)-socle division module, not a completed normalization.',
            'base_forms':[{'name':f['name'],'weight':f['weight']} for f in base.forms],
            'rows':rows,'bases':bases,'reverse_QQ_ranks_verified':True,
            'both_multiplication_certificates_verified':True}


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--max-weight',type=int,default=24)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    start=monotonic();result=compute(args.max_weight)
    result['seconds']=monotonic()-start
    args.output.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({'status':'PASS','seconds':result['seconds']}))
