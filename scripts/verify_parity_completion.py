#!/usr/bin/env python3
"""Exact source identities and arithmetic for the parity completion theorems.

This checks the source polynomials, the 23 nullcone bidegrees, the new
module degree bounds, the integer maxima used for conductor bounds, and
all 395 bigraded compressed Hilbert blocks and the eleven-form quotient
using two integer character algorithms.
The global normalization, reflexivity, CM, and termination arguments are
mathematical proofs in the manuscript, not conclusions of this script.
No coefficient file or previous computation output is required.
"""
import argparse
import json
from collections import Counter
from functools import lru_cache
from math import comb
from pathlib import Path
from time import monotonic

import sympy as sp

from compute_boundary_module import W
from compute_even_module import nullcone_equations
from verify_hilbert_rational import rational_coefficients


def source_checks():
    a, b = sp.symbols('a0:6'), sp.symbols('b0:9')
    c = sp.Symbol('c')
    variables = a+b
    weights = [4]*6+[6]*9
    ell = [i-4 for i in range(6)]+[j-6 for j in range(9)]

    def derivative(f):
        return sp.expand(sum((i+1)*a[i+1]*sp.diff(f,a[i]) for i in range(5))
                         +sum((j+1)*b[j+1]*sp.diff(f,b[j]) for j in range(8)))

    def degree(f, grading):
        values = {sum(x*y for x,y in zip(m,grading))
                  for m in sp.Poly(f,*variables).monoms()}
        assert len(values)==1
        return values.pop()

    H = 2*a[5]*b[4]-2*a[4]*b[5]+3*a[3]*b[6]-7*a[2]*b[7]+28*a[1]*b[8]
    D16 = (3*a[3]**2*a[4]**2-8*a[2]*a[4]**3-10*a[3]**3*a[5]
           +30*a[2]*a[3]*a[4]*a[5]-25*a[2]**2*a[5]**2)
    g0 = a[5]*(20*a[1]*a[5]-8*a[2]*a[4]+3*a[3]**2)
    V, W22 = a[5]*H, b[8]*D16
    delta = 560**2*b[8]*H**2
    n = 25*a[5]**2*D16
    for name,f,k,l in [('H',H,10,-1),('D16',D16,16,-2),
                       ('g0',g0,12,-1),('V14',V,14,0),
                       ('W22',W22,22,0),('delta',delta,26,0),('n',n,24,0)]:
        assert derivative(f)==0,name
        assert (degree(f,weights),degree(f,ell))==(k,l),name
    # Primitive linear H and coprimalities used for every colon equality.
    coefficients = [sp.diff(H,a[i]) for i in range(1,6)]
    assert sp.Poly(H,*a[1:]).total_degree()==1
    divisor = coefficients[0]
    for f in coefficients[1:]: divisor=sp.gcd(divisor,f)
    assert divisor==1
    for f in [b[8],a[5],D16,g0]: assert sp.gcd(H,f)==1
    assert sp.gcd(a[5],b[8])==1
    Hc = H.subs(b[8],c**2)
    assert sp.gcd(c,Hc)==1
    c_coefficients=[co.subs(b[8],c**2) for co in coefficients]
    divisor=c_coefficients[0]
    for f in c_coefficients[1:]: divisor=sp.gcd(divisor,f)
    assert divisor==1
    q, P = 560*c*Hc, 5*c*a[5]*D16
    Vc, Wc, dc = (f.subs(b[8],c**2) for f in [V,W22,delta])
    identities = [q*q-dc,q*n-2800*P*Vc,q*P-2800*Vc*Wc,
                  P*P-n*Wc,n*c-5*a[5]*P]
    assert all(sp.expand(f)==0 for f in identities)
    assert W22 != 0 and sp.expand(delta*W22) != 0
    beta=[(1-i,i-4) for i in range(6)]
    critical=[tuple(-(beta[2][j]+beta[3][j])/sp.Integer(3) for j in range(2)),
              tuple(-2*beta[4][j]/sp.Integer(3) for j in range(2)),
              tuple(-2*beta[1][j]/sp.Integer(3) for j in range(2))]
    assert critical==[(1,1),(2,0),(0,2)]
    return {'D_invariance_and_bidegrees':True,'primitive_linear_H':True,
            'coprimalities':True,'five_parity_identities':True,
            'three_strongly_critical_weight_identities':True,
            'ordinary_square_obstruction_weights':{'M_min':13,'W22':22,
                                                   'J_min':26,'delta_W22':48}}


def coefficient_bounds():
    forms = nullcone_equations()
    positions=[W.index(16-3*i) for i in range(6)]
    rows=[]
    for f in forms:
        degrees={sum(m[i] for i in positions) for m in f['poly']}
        assert len(degrees)==1,f['name']
        d=degrees.pop()
        assert (f['weight']-4*d)%6==0
        e=(f['weight']-4*d)//6
        assert d>=0 and e>=0
        rows.append({'name':f['name'],'k':f['weight'],'d':d,'e':e,'t':d+e})
    seven={'Q2','M1','Q3','K_2_0','M2','FG2','FGH'}
    eight=seven|{'K_3_1'}
    assert seven.issubset({f['name'] for f in rows})
    assert sum(f['d'] for f in rows)==41
    assert sum(f['e'] for f in rows)==59
    assert sum(f['t'] for f in rows)==100
    assert sum(f['k'] for f in rows)==518
    t_remaining=sorted(f['t'] for f in rows if f['name'] not in seven)
    k_remaining=sorted(f['k'] for f in rows if f['name'] not in eight)
    assert (sum(t_remaining[:10]),sum(t_remaining[:9]))==(43,38)
    assert (sum(k_remaining[:10]),sum(k_remaining[:9]))==(226,196)
    # Positive gradings attain their minimum on these finite ranges;
    # larger d or e can only increase either objective.
    def canonical_min(ell,grading):
        return 6*grading[0]+9*grading[1]+min(
            grading[0]*d+grading[1]*e
            for d in range(ell+1) for e in range(ell+1) if d+2*e>=ell)
    assert canonical_min(26,(4,6))==156
    assert canonical_min(25,(4,6))==154
    assert canonical_min(26,(1,1))==canonical_min(25,(1,1))==28
    A_k = 518-156-sum(k_remaining[:10])
    L_k = 518-154-sum(k_remaining[:10])
    L_relation = 518-154-sum(k_remaining[:9])
    A_t=100-28-sum(t_remaining[:10])
    A_t_relation=100-28-sum(t_remaining[:9])
    assert (A_k,L_k,L_relation,A_t,A_t_relation)==(136,138,168,29,34)
    admissible=[(d,e) for d in range(35) for e in range(23)
                if 4*d+6*e<=A_k and d+e<=A_t]
    n_even=max(2*e for d,e in admissible)
    q_even=max(2*(d+e) for d,e in admissible)
    I_even=max(2*d+4*e-1 for d,e in admissible if e>0)
    assert (n_even,q_even,I_even)==(44,58,89)
    # The odd bounds follow from the separately proved local-cohomology
    # and hyper-Tor theorem, not by assuming M is Cohen--Macaulay.
    odd_admissible=[(d,e) for d in range(34) for e in range(23)
                    if 4*d+6*e+3<=135 and d+e<=28]
    n_odd=max(2*e+1 for d,e in odd_admissible)
    q_odd=max(2*(d+e)+1 for d,e in odd_admissible)
    I_odd=max(2*d+4*e+1 for d,e in odd_admissible)
    assert (n_odd,q_odd,I_odd)==(45,57,89)
    component_steps=max(2*r+2*d-1 for k in range(137)
                        for d in range(k//4+1)
                        if (k-4*d)%3==0
                        for r in [(k-4*d)//3] if r>0)
    assert component_steps==89
    # All admissible points are a superset of the actual module degrees;
    # these are sufficient uniform exponents, not claimed optimal ones.
    return {'nullcone_bidegrees':rows,'remaining_t_weights':t_remaining,
            'remaining_k_weights':k_remaining,
            'A_module_bounds':{'k_generators':A_k,'t_generators':A_t,
                               't_relations':A_t_relation},
            'L_module_bounds':{'k_generators':L_k,'k_P_relations':L_relation,
                               'k_A_relations':A_k+L_k,
                               't_generators':A_t,'t_P_relations':A_t_relation},
            'I_H_module_bounds':{'k_generators':L_k+10,
                                 'k_P_relations':L_relation+10,
                                 'k_A_relations':A_k+L_k+10,
                                 't_generators':A_t+2,
                                 't_P_relations':A_t_relation+2},
            'M_module_bounds':{'k_generators':135,'k_P_relations':165,
                               'k_A_relations':271,'t_M0_generators':28,
                               't_M0_P_relations':33},
            'J_module_bounds':{'k_generators':148,'k_P_relations':178,
                               'k_A_relations':284,'t_generators':31,
                               't_P_relations':36},
            'conductor_exponents':{'n':max(n_even,n_odd),
                                  'q5':max(q_even,q_odd),'I':max(I_even,I_odd)},
            'C_star_completion_steps':{'fixed_colon':component_steps,'q_radical':58},
            'critical_weights':[[-1,-2],[-2,-1],[-3,0],[0,-3]]}


@lru_cache(None)
def rectangle_partitions(d, width):
    """Coefficients of the Gaussian binomial [d+width choose width]."""
    if d == 0 or width == 0:
        return (1,)
    smaller_width = rectangle_partitions(d, width-1)
    smaller_height = rectangle_partitions(d-1, width)
    result = [0]*(d*width+1)
    for i,x in enumerate(smaller_width): result[i] += x
    for i,x in enumerate(smaller_height): result[i+width] += x
    return tuple(result)


@lru_cache(None)
def even_bigraded_dimension(d, e):
    if d < 0 or e < 0:
        return 0
    left, right = rectangle_partitions(d,5), rectangle_partitions(e,8)
    target = d+2*e
    def coefficient(i):
        return right[i] if 0 <= i < len(right) else 0
    return sum(x*(coefficient(target-i)-coefficient(target-1-i))
               for i,x in enumerate(left))


def compressed_even_dimensions():
    seven=[(2,0),(1,1),(3,0),(0,2),(2,1),(1,2),(1,3)]
    factor={(0,0):1}
    for a,b in seven:
        nxt=Counter(factor)
        for (d,e),value in factor.items(): nxt[d+a,e+b] -= value
        factor={key:value for key,value in nxt.items() if value}
    # Independent character construction: count monomials with variable
    # weights 0,...,m, one variable at a time, with arbitrary multiplicity.
    def monomial_characters(max_degree,m):
        rows=[[0]*(m*max_degree+1) for _ in range(max_degree+1)]
        rows[0][0]=1
        for weight in range(m+1):
            for degree in range(1,max_degree+1):
                for value in range(weight,m*degree+1):
                    rows[degree][value] += rows[degree-1][value-weight]
        for degree,row in enumerate(rows):
            assert sum(row)==comb(degree+m,m)
            assert tuple(row[:degree*m+1])==rectangle_partitions(degree,m)
        return rows
    monomial_characters(34,5)
    monomial_characters(22,8)
    exact_series=rational_coefficients(136)
    for weight in range(0,137,2):
        value=sum(even_bigraded_dimension(d,e)
                  for d in range(weight//4+1) for e in range(weight//6+1)
                  if 4*d+6*e==weight)
        assert value==exact_series[weight],('Hilbert comparison',weight,value)
    rows=[]
    for d in range(35):
        for e in range(23):
            if 4*d+6*e > 136 or d+e > 29:
                continue
            full=even_bigraded_dimension(d,e)
            reduced=sum(value*even_bigraded_dimension(d-a,e-b)
                        for (a,b),value in factor.items())
            assert reduced >= 0,(d,e,reduced)
            rows.append({'d':d,'e':e,'k':4*d+6*e,'A':full,'A_mod_seven':reduced})
    result={'admissible_bidegrees':len(rows),
            'A_dimension_sum':sum(row['A'] for row in rows),
            'quotient_dimension_sum':sum(row['A_mod_seven'] for row in rows),
            'largest_quotient_block':max(rows,key=lambda row:row['A_mod_seven']),
            'all_even_Hilbert_coefficients_through_136_verified':True,
            'independent_monomial_characters_verified':True,
            'rows':rows}
    assert result['admissible_bidegrees']==395
    assert result['A_dimension_sum']==9789449
    assert result['quotient_dimension_sum']==87128
    assert result['largest_quotient_block']['A_mod_seven']==2094
    quotient=[v if k%2==0 else 0 for k,v in enumerate(exact_series)]
    regular_weights=[8,10,12,12,14,16,18,22,30,36,48]
    for weight in regular_weights:
        quotient=[v-(quotient[k-weight] if k>=weight else 0)
                  for k,v in enumerate(quotient)]
    assert min(quotient)>=0
    assert sum(quotient)==16958 and max(quotient)==680
    assert sum(quotient[60:])==15895 and quotient[136]==680
    result['eleven_form_quotient']={
        'weights':regular_weights,'dimensions':quotient,
        'dimension_sum':sum(quotient),'largest_dimension':max(quotient),
        'new_dimension_sum_above_58':sum(quotient[60:])}
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path)
    args=parser.parse_args()
    start=monotonic()
    result={'status':'PASS','field':'QQ','source':source_checks(),
            'arithmetic':coefficient_bounds(),
            'compressed_even_quotient':compressed_even_dimensions(),
            'scope':'Source identities and finite degree arithmetic; global theorems are proved in the manuscript.'}
    result['seconds']=round(monotonic()-start,3)
    if args.output:
        args.output.parent.mkdir(parents=True,exist_ok=True)
        args.output.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({'status':result['status'],'seconds':result['seconds'],
                      'conductor_exponents':result['arithmetic']['conductor_exponents'],
                      'compressed_dimension_sum':result['compressed_even_quotient']['quotient_dimension_sum']}))


if __name__=='__main__': main()
