#!/usr/bin/env python3
"""Exact two-chart coordinate recovery for the finite E14 completion base.

Verifies full source identities and all coordinates on q5 != 0 and n != 0.
The global intersection and fixed ideal-quotient iteration are proved
in the manuscript; no bounded computation is used to assert normalization.
"""
import argparse
import json
from math import factorial
from pathlib import Path

import sympy as sp

from verify_normalization_charts import q5_context, independent_top_transvectant
from verify_plucker import construct_source
from compute_even_module import source_transvectant, binary_power


def new_forms(context):
    d=context
    a,b,c,H=d['a'],d['b'],d['c'],d['H']
    X30=H**2*(8*c**2*a[4]-5*a[5]*b[7])
    X46=H**3*(32*c**4*a[3]-16*c**2*a[4]*b[7]+5*a[5]*b[7]**2)
    Y48=H**3*(32*c**4*b[5]-24*c**2*b[6]*b[7]+7*b[7]**3)
    # All four coefficients of (f,g)_5, independently by differentiation.
    gc=list(b)+[c**2]
    fg5=[sp.expand(sum(
        (-1)**j*factorial(5)*sp.Rational(factorial(i+j)*factorial(8-i-j),
                                       factorial(i)*factorial(3-i))
        *a[5-j]*gc[i+j] for j in range(6))) for i in range(4)]
    B22=source_transvectant(list(reversed(fg5)),3,
                           binary_power(list(reversed(gc)),2,2),16,2)
    forms={'X30':X30,'X46':X46,'Y48':Y48,'B22':B22}
    _,_,_,_,_,deriv=construct_source()
    source=a+b+(c,)
    for name,f in forms.items():
        assert deriv(f)==0,name
        weights=[4]*6+[6]*8+[3]
        ells=list(range(-4,2))+list(range(-6,2))+[1]
        grades={(sum(e*w for e,w in zip(mon,weights)),
                 sum(e*h for e,h in zip(mon,ells)))
                for mon in sp.Poly(f,*source).monoms()}
        assert grades=={(int(name[1:]),0)},(name,grades)
    return forms


def verify_laurent_chart(context=None):
    d=context or q5_context()
    nf=new_forms(d)
    a,b,c,H=d['a'],d['b'],d['c'],d['H']
    qs,vs,sl=d['qs'],d['vs'],d['sl']
    p35=sp.expand(qs[2]*vs[4]-qs[4]*vs[2])
    K31=d['nc']['K_3_1']
    K43=d['nc']['K_4_3']
    # K31 and K43 here are their fixed T restrictions.
    generators={
        'q2':qs[1].subs(sl),'q3':qs[2].subs(sl),'q5':qs[4].subs(sl),
        'q7':qs[6].subs(sl),'V14':d['V'].subs(sl),'M16':d['M16'].subs(sl),
        'K31':K31,'K43':K43,'p35':p35.subs(sl),'F32':d['F32'].subs(sl),
        'X30':nf['X30'].subs(sl),'X46':nf['X46'].subs(sl),'Y48':nf['Y48'].subs(sl)}
    Ht=sp.expand(H.subs(sl))
    expected={'X30':8*Ht**2*a[4], 'X46':32*Ht**3*a[3],
              'Y48':32*Ht**3*b[5],'F32':16*Ht**2*b[6]}
    assert all(sp.expand(generators[k]-v)==0 for k,v in expected.items())
    A,B=sp.symbols('A0:6'),sp.symbols('B0:7')
    formal={name:sp.Symbol(name) for name in generators}
    q2,q3,q5,q7,V,M,K3,K4,p3,F,X,Y,Z=[formal[k] for k in
        ['q2','q3','q5','q7','V14','M16','K31','K43','p35','F32','X30','X46','Y48']]
    h=q5/560
    inverse=[
        (A[5],V/h), (A[4],X/(8*h**2)), (A[3],Y/(32*h**3)),
        (B[5],Z/(32*h**3)), (B[6],F/(16*h**2)),
        (A[2],(10*A[5]*B[5]-12*A[4]*B[6]-q2)/56),
        (B[4],(q3-60*B[6]**2)/224),
        (B[3],(p3/q5-20*B[5]*B[6])/280),
        (A[1],(h-3*A[3]*B[6]+2*A[4]*B[5]-2*A[5]*B[4])/28),
        (A[0],(14400*A[5]*(2*B[3]+2*B[5]*B[6])
               -34560*A[4]*(2*B[4]+B[6]**2)+224640*A[3]*B[5]
               -1048320*A[2]*B[6]-M)/62899200),
        (B[2],K3-5*B[5]**2/112-15*B[6]**3/784),
        (B[1],(q7/4+8*B[4]*B[5]-36*B[3]*B[6])/784),
        (B[0],K4-(6*B[6]**4+112*B[5]**2*B[6]-224*B[4]*B[6]**2)/175616),
    ]
    sub={formal[k]:v for k,v in generators.items()}
    coordinates=dict(zip(A,a))|dict(zip(B,b[:7]))
    for name,f in inverse:
        assert sp.cancel(f.subs(sub,simultaneous=True)
                         .subs(coordinates,simultaneous=True)-coordinates[name])==0,name
    Mexpected=(14400*a[5]*(2*b[3]+2*b[5]*b[6])
               -34560*a[4]*(2*b[4]+b[6]**2)+224640*a[3]*b[5]
               -1048320*a[2]*b[6]-62899200*a[0])
    assert sp.expand(generators['M16']-Mexpected)==0
    return {
        'status':'PASS','source_D_and_gradings':{k:[int(k[1:]),0] for k in nf},
        'new_source_forms':{k:str(v) for k,v in nf.items() if k!='B22'},
        'laurent_generators':list(generators),
        'generator_weights':dict(zip(generators,[10,12,13,21,14,16,18,24,28,32,30,46,48])),
        'inverted_generator':'q5','all_coordinates_recovered':13,
        'inverse_formulas':{str(k):str(v) for k,v in inverse},
        'M16_T_formula':str(Mexpected),
        'all_new_denominators':'powers of q5 only',
        'algebraic_independence_proof':'The 13 elements generate R_q5, whose fraction field has transcendence degree 13. Their Laurent presentation therefore has zero kernel.',
        'result':'R_q5=C[q5^+-1,q2,q3,q7,V14,M16,K31,K43,p35,F32,X30,X46,Y48]',
        'scope':'This is the full q5-chart; no global generation assertion.'}


def verify_extra_counterfamily(context=None):
    d=context or q5_context()
    nf=new_forms(d)
    a,b,c=d['a'],d['b'],d['c']
    L=sp.Symbol('lambda')
    tau=sp.Rational(289,1080)
    family=dict.fromkeys(a+b+(c,),0)
    family.update({c:1,a[3]:1,a[1]:sp.Rational(1,84),a[0]:L/280,
                   b[6]:1,b[5]:L,b[4]:tau,b[3]:-L/14,
                   b[1]:(8*tau+sp.Rational(18,7))*L/784})
    q=[sp.expand(f.subs(family)) for f in d['qs']]
    v=[sp.expand(f.subs(family)) for f in d['vs']]
    minors={f'p{i+1}{j+1}':sp.expand(q[i]*v[j]-q[j]*v[i])
            for i in range(7) for j in range(i+1,7)}
    nc=d['nc']; reduced=dict(nc,Khat30=nc['K_5_1']+nc['K_5_4'])
    names=['Q4','Q5','M2','M3','M4','M5','M6','FG2','FGH','FH2',
           'K_3_1','K_4_3','Khat30','K_6_9','K_7_12']
    extras={k:sp.expand(reduced[k].subs(family)) for k in names}
    low={k:sp.expand(d[v].subs(family)) for k,v in
         [('E14','E'),('U14','U'),('V14','V'),('A20','A20'),('F32','F32')]}
    observed=q+list(minors.values())+list(extras.values())+list(low.values())
    assert all(sp.expand(f.subs(L,-L)-f)==0 for f in observed)
    assert q[4]==sp.Rational(5600,3)
    assert low['A20']==1136678400 and low['F32']==sp.Rational(1600,9)
    assert all(extras[k]==0 for k in ['FG2','FGH','FH2'])
    assert extras['K_3_1']==sp.Rational(5,112)*L**2+sp.Rational(15,784)
    witness=sp.expand(nf['B22'].subs(family))
    assert witness==-1105920*L
    return {
        'status':'PASS','family':{str(k):str(v) for k,v in family.items()},
        'q_values':list(map(str,q)),
        'nonzero_minors':{k:str(v) for k,v in minors.items() if v!=0},
        'fifteen_added_forms':{k:str(v) for k,v in extras.items()},
        'E_U_V_A20_F32':{k:str(v) for k,v in low.items()},
        'all_28_plus_15_plus_4_images_even_in_lambda':True,
        'image_of_C14_A20_F32_q5':'C[lambda^2]',
        'image_of_R_q5':'C[lambda]',
        'witness_B22':{'definition':'((f,g)_5,g^2)_2(1,0)',
                        'weight':22,'D_zero_and_ell_zero':True,
                        'restriction':str(witness)},
        'scope':'A20 and F32 do not recover the full q5-chart. No assertion that adding B22 alone suffices.'}


def verify_n_chart(context=None):
    d=context or q5_context()
    a,b,c=d['a'],d['b'],d['c']
    q1,q2,q3,q4=d['qs'][:4]
    D16=(3*a[3]**2*a[4]**2-8*a[2]*a[4]**3-10*a[3]**3*a[5]
         +30*a[2]*a[3]*a[4]*a[5]-25*a[2]**2*a[5]**2)
    P=5*c*a[5]*D16
    n=2*q1**3-q4**2
    L=D16*(8*c**2*a[4]-5*a[5]*b[7])
    T=D16*(c**2*(42*a[4]**2-35*a[3]*a[5])
           +25*a[5]**2*b[6]-35*a[4]*a[5]*b[7])
    z=c/a[5]
    B7=b[7]/a[5]-8*c**2*a[4]/(5*a[5]**2)
    B6=b[6]-7*a[4]*b[7]/(5*a[5])+28*a[4]**2*c**2/(25*a[5]**2)
    identities={'z':n*z-5*P,'B7':n*B7+5*L,
                'B6':n**2*B6-n*T+7*q1*P**2}
    assert all(sp.cancel(f)==0 for f in identities.values())
    normalized={a[5]:1,a[4]:0}
    assert sp.expand(q1.subs(normalized)+5*a[3])==0
    assert sp.expand(q4.subs(normalized)-25*a[2])==0
    assert sp.expand(d['nc']['Q4'].subs(normalized)-a[1])==0
    assert sp.expand(d['nc']['Q5'].subs(normalized)-a[0])==0
    x=sp.Symbol('x')
    f=sum(a[i]*x**i for i in range(6)).subs(normalized)
    triangular=[]
    for r in range(1,7):
        fr=sp.Poly(f**r,x)
        J=independent_top_transvectant(
            [fr.nth(i) for i in range(5*r+1)],list(b)+[c**2],r+2)
        leading=sp.Rational(factorial(5*r)*factorial(r+2),factorial(4*r-2))
        assert sp.diff(J,b[6-r])==leading
        assert all(sp.diff(J,b[j])==0 for j in range(6-r))
        B8=sp.Symbol('B8')
        assert sp.Poly(J.xreplace({c**2:B8}),*b,B8).total_degree()<=1
        if r==1:assert sp.expand(J-36*q2.subs(normalized))==0
        triangular.append({'r':r,'weight':4*r+6,'variable':f'B{6-r}',
                           'leading_coefficient':str(leading),
                           'tail':str(sp.expand(J-leading*b[6-r]))})
    return {'status':'PASS','source_identities':list(identities),
            'source_identity_residuals_zero':True,
            'S_coordinate_recovery':{'A3':'-q1/5','A2':'q4/25',
                'A1':'Q4','A0':'Q5','z':'5*P/n','B7':'-5*L26/n',
                'B6':'T30/n-7*q1*P^2/n^2'},
            'triangular_J_recovery':triangular,
            'all_coordinates_recovered':13,
            'polynomial_generators':['q1','q4','Q4','Q5','P','L26','T30',
                                    'q2','J14','J18','J22','J26','J30'],
            'inverted_polynomial':'n=2*q1^3-q4^2',
            'result':'R_n=Bred[L26,T30]_n',
            'pole_bounds':{'A0_A1_A2_A3':0,'z':1,'B7':1,'B0_to_B6':2},
            'scope':'Full n-chart; global intersection follows from the four boundary divisors.'}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path)
    args=parser.parse_args()
    d=q5_context()
    report={'laurent_chart':verify_laurent_chart(d),
            'counterfamily':verify_extra_counterfamily(d),
            'n_chart':verify_n_chart(d)}
    if args.output:
        args.output.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({'status':'PASS','coordinates':13,'new_forms':4,
                      'counterfamily':'C[lambda^2] proper in C[lambda]',
                      'output':str(args.output) if args.output else None},indent=2))


if __name__=='__main__':
    main()
