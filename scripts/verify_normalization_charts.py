#!/usr/bin/env python3
"""Exact audits of normalization charts and residual boundary fibers for E14.

The q1*q5 chart and the c=0 chart use independent source calculations.
The former recovers all T coordinates, including the A5=0 boundary; the
latter independently differentiates the defining transvectants.  The
finite-module gluing, R1 and intersection arguments are in the manuscript,
not inferred from bounded computations.  No scratch inputs are required.

2026-11-27. Run from the repository root:
  python scripts/verify_normalization_charts.py --output /tmp/charts.json
"""
import argparse
import json
from math import factorial
from pathlib import Path

import sympy as sp

from verify_plucker import construct_source, construct_extra_columns
from compute_even_module import (W, nullcone_equations,
                                 source_transvectant, binary_power)


def q5_context():
    a, b, c, q, v, deriv = construct_source()
    extra_q, extra_v, _ = construct_extra_columns(a, b, c)
    H = (28*a[1]*c**2-7*a[2]*b[7]+3*a[3]*b[6]
         -2*a[4]*b[5]+2*a[5]*b[4])
    qs = q+[560*c*H]+extra_q
    vs = v+[-140*b[7]*H]+extra_v
    E = (10*a[5]**2*b[4]-10*a[4]*a[5]*b[5]+4*a[4]**2*b[6]
         +5*a[3]*a[5]*b[6]-7*a[3]*a[4]*b[7]+7*a[3]**2*c**2)
    U = (40*a[5]**2*b[4]-40*a[4]*a[5]*b[5]+12*a[4]**2*b[6]
         +30*a[3]*a[5]*b[6]-21*a[3]*a[4]*b[7]
         -35*a[2]*a[5]*b[7]+56*a[2]*a[4]*c**2)
    V = a[5]*H
    sl = {c: 1, b[7]: 0}
    t_by_weight = {16-3*i: a[i] for i in range(6)}
    t_by_weight.update({24-3*j: b[j] for j in range(7)})
    tvars = [t_by_weight[w] for w in W]
    nc = {row['name']: sp.Add(*[
        coefficient*sp.prod(x**e for x, e in zip(tvars, mon))
        for mon, coefficient in row['poly'].items()])
        for row in nullcone_equations()}
    fcoeff, gcoeff = list(reversed(a)), [c**2]+list(reversed(b))
    M16 = source_transvectant(fcoeff, 5, binary_power(gcoeff, 2, 5), 16, 5)
    A20 = source_transvectant(binary_power(fcoeff, 2, 6), 10,
                             binary_power(gcoeff, 2, 6), 16, 6)
    F32 = H**2*(16*c**2*b[6]-7*b[7]**2)
    assert sp.expand(M16.subs(sl)-nc['FG2']) == 0
    assert sp.expand(nc['M2']-(5760*E+1440*U+2880*V).subs(sl)) == 0
    source = a+b+(c,)
    for polynomial, weight in [(A20, 20), (F32, 32)]:
        assert deriv(polynomial) == 0
        monomials = sp.Poly(polynomial, *source).monoms()
        assert {sum(e*w for e, w in zip(m, [4]*6+[6]*8+[3]))
                for m in monomials} == {weight}
        assert {sum(e*h for e, h in zip(m, list(range(-4, 2))
                    +list(range(-6, 2))+[1])) for m in monomials} == {0}
    return dict(a=a, b=b, c=c, qs=qs, vs=vs, H=H, E=E, U=U, V=V,
                sl=sl, nc=nc, M16=M16, A20=A20, F32=F32)


def verify_q5_coordinate_recovery(context=None):
    d = context or q5_context()
    a, b, sl = d['a'], d['b'], d['sl']
    qq = [sp.expand(f.subs(sl)) for f in d['qs']]
    uu = [sp.expand(f.subs(sl)) for f in d['vs']]
    Q1,Q2,Q3,Q4,Q5,Q6,Q7 = sp.symbols('q1 q2 q3 q4 q5 q6 q7')
    u1,u2,u3,u4,u6,u7 = sp.symbols('u1 u2 u3 u4 u6 u7')
    e,v,m,k = sp.symbols('E14 V14 M16 K31')
    formal = [Q1,Q2,Q3,Q4,Q5,Q6,Q7,u1,u2,u3,u4,u6,u7,e,v,m,k]
    values = qq+[uu[i-1] for i in [1,2,3,4,6,7]]
    values += [d['E'].subs(sl),d['V'].subs(sl),d['M16'].subs(sl),d['nc']['K_3_1']]
    sub = dict(zip(formal, values))
    A, B = sp.symbols('A0:6'), sp.symbols('B0:7')
    coordinates = dict(zip(A,a)) | dict(zip(B,b[:7]))
    generic = [
        (A[5],560*v/Q5), (A[4],(Q4-5*A[5]*u1)/(2*Q1)),
        (A[3],-(u4+2*A[4]*u1)/(2*Q1)),
        (A[2],(u1+A[3]*A[4])/(5*A[5])),
        (B[6],2*(e-7*A[3]**2+A[4]*(Q2+56*A[2])/4+5*A[5]*u2/8)/Q1),
        (B[5],(Q2+56*A[2]+12*A[4]*B[6])/(10*A[5])),
        (B[4],(Q3-60*B[6]**2)/224),
        (B[3],(-u3-20*B[5]*B[6])/280),
        (A[1],(Q5/560-3*A[3]*B[6]+2*A[4]*B[5]-2*A[5]*B[4])/28),
        (A[0],(5*A[5]*B[3]-4*A[4]*B[4]+5*A[3]*B[5]-10*A[2]*B[6]-Q6/(4*A[5]))/280),
        (B[2],(5*B[5]**2-12*B[4]*B[6]-u6/A[5]**2)/56),
        (B[1],(Q7/4+8*B[4]*B[5]-36*B[3]*B[6])/784),
        (B[0],(u7-6*B[6]**4-112*B[5]**2*B[6]+224*B[4]*B[6]**2)/175616),
    ]
    for name, f in generic:
        assert sp.cancel(f.subs(sub, simultaneous=True)
                         .subs(coordinates, simultaneous=True)-coordinates[name]) == 0
    # All the following equations are in R/(A5), localized at q1*q5.
    residual = [
        (A[4],Q4/(2*Q1)), (A[3],-u1/A[4]),
        (B[6],(e-7*A[3]**2)/(2*Q1)),
        (B[4],(Q3-60*B[6]**2)/224),
        (B[5],(u2+12*A[3]*B[6])/(12*A[4])),
        (A[2],(-Q2-12*A[4]*B[6])/56),
        (A[1],(Q5/560-3*A[3]*B[6]+2*A[4]*B[5])/28),
        (B[3],(-u3-20*B[5]*B[6])/280),
        (A[0],(-34560*A[4]*(2*B[4]+B[6]**2)+224640*A[3]*B[5]
               -1048320*A[2]*B[6]-m)/62899200),
        (B[2],k-5*B[5]**2/112-15*B[6]**3/784),
        (B[1],(Q7/4+8*B[4]*B[5]-36*B[3]*B[6])/784),
        (B[0],(u7-6*B[6]**4-112*B[5]**2*B[6]+224*B[4]*B[6]**2)/175616),
    ]
    sub0 = {key: sp.expand(value.subs(a[5], 0)) for key, value in sub.items()}
    for name, f in residual:
        assert sp.cancel(f.subs(sub0, simultaneous=True)
                         .subs(coordinates, simultaneous=True).subs(a[5],0)
                         -coordinates[name]) == 0
    assert sp.expand((2*a[4]**2-qq[0]).subs(a[5],0)) == 0
    M0 = sp.expand(d['M16'].subs(sl).subs(a[5],0))
    K31 = sp.expand(d['nc']['K_3_1'])
    assert sp.diff(M0,a[0]) == -62899200
    assert sp.diff(K31,b[2]) == 1
    return {
        'status':'PASS', 'generic_coordinates':len(generic),
        'A5_zero_coordinates':len(residual),
        'generic_formulas':{str(k):str(f) for k,f in generic},
        'A5_zero_formulas':{str(k):str(f) for k,f in residual},
        'M16_at_A5_zero':str(M0),'K31_in_T':str(K31),
        'A4_inverse_mod_A5':'2*A4/q1',
        'chart_equality':'Bred[U14,V14][(q1*q5)^-1]=R[(q1*q5)^-1]',
        'proof_dependency':'Finite M=R/C, M_A5=0 and C surjects onto R/A5R imply M=A5*M and A5^N*M=0, hence M=0.',
        'scope':'Full recovery on q1*q5, not equality on all q5.'}


def verify_q5_residual_families(context=None):
    d=context or q5_context()
    a,b,c=d['a'],d['b'],d['c']
    nc=d['nc']
    names=['Q4','Q5','M2','M3','M4','M5','M6','FG2','FGH','FH2',
           'K_3_1','K_4_3','Khat30','K_6_9','K_7_12']
    reduced=dict(nc,Khat30=nc['K_5_1']+nc['K_5_4'])
    sigma,t,lam=sp.symbols('sigma t lambda')
    common=dict.fromkeys(a+b+(c,),0)
    common.update({c:1,a[1]:t})
    families=[common|{a[3]:sigma},common|{b[6]:lam}]
    records=[]
    for number,family in enumerate(families,1):
        qs=[sp.expand(f.subs(family)) for f in d['qs']]
        vs=[sp.expand(f.subs(family)) for f in d['vs']]
        minors={f'p{i+1}{j+1}':sp.expand(qs[i]*vs[j]-qs[j]*vs[i])
                for i in range(7) for j in range(i+1,7)}
        extras={name:sp.expand(reduced[name].subs(family)) for name in names}
        low={name:sp.expand(d[key].subs(family))
             for name,key in [('E14','E'),('U14','U'),('V14','V'),
                              ('A20','A20'),('F32','F32')]}
        images=qs+list(minors.values())+list(extras.values())
        images += [low[name] for name in ['E14','U14','V14']]
        assert qs[4] == 15680*t
        if number==1:
            assert extras['M2']==40320*sigma**2
            assert low['E14']==7*sigma**2 and low['U14']==low['V14']==0
            assert low['A20']==8302694400*t*sigma
            assert all(all(mon[0]%2==0 for mon in sp.Poly(f,sigma,t).monoms())
                       for f in images)
            ring='C[t,t^-1,sigma^2] proper in C[t,t^-1,sigma]'
        else:
            assert qs[2]==60*lam**2
            assert extras['K_3_1']==sp.Rational(15,784)*lam**3
            assert all(low[name]==0 for name in ['E14','U14','V14','A20'])
            assert low['F32']==12544*t**2*lam
            assert all(all(mon[0]!=1 for mon in sp.Poly(f,lam,t).monoms())
                       for f in images+[low['A20']])
            ring='C[t,t^-1,lambda^2,lambda^3] proper in C[t,t^-1,lambda]'
        records.append({'family':number,'q_values':list(map(str,qs)),
                        'nonzero_minors':{k:str(v) for k,v in minors.items() if v!=0},
                        'reduced_fifteen_forms':{k:str(v) for k,v in extras.items()},
                        'additional_forms':{k:str(v) for k,v in low.items()},
                        'localized_image':ring})
    return {'status':'PASS','families':records,
            'A20_definition':'(f^2,g^2)_6(1,0)',
            'A20_source_D_weight_ell':[True,20,0],
            'F32_source_D_weight_ell':[True,32,0],
            'scope':'C14_q5 is proper; even C14[A20]_q5 is proper. F32 repairs the displayed cusp fiber only; no full q5 generation is asserted.'}



def independent_top_transvectant(left, right, order):
    """Evaluate at (u,v)=(1,0), independently from repository helpers.

    Inputs list coefficients in increasing powers of u.  This formula is
    obtained by differentiating each monomial before evaluating at (1,0).
    """
    m, n = len(left) - 1, len(right) - 1
    return sp.expand(sum(
        sp.Rational((-1)**j * factorial(order) * factorial(m-j)
                    * factorial(n-order+j),
                    factorial(m-order) * factorial(n-order))
        * left[m-j] * right[n-order+j]
        for j in range(order+1)))



def verify_c_boundary_and_radical_division():
    a, b, c, qs, vs, D = construct_source()
    source = a + b + (c,)
    q1, q2, q3, q4 = qs
    H = (28*a[1]*c**2 - 7*a[2]*b[7] + 3*a[3]*b[6]
         - 2*a[4]*b[5] + 2*a[5]*b[4])
    q5 = 560*c*H
    q6 = 4*c*a[5]*(5*a[5]*b[3] - 4*a[4]*b[4] + 5*a[3]*b[5]
                    - 10*a[2]*b[6] + 35*a[1]*b[7] - 280*a[0]*c**2)
    P = sp.expand(q1*vs[3] - q4*vs[0])
    n = sp.expand(2*q1**3 - q4**2)
    D16 = (3*a[3]**2*a[4]**2 - 8*a[2]*a[4]**3 - 10*a[3]**3*a[5]
           + 30*a[2]*a[3]*a[4]*a[5] - 25*a[2]**2*a[5]**2)
    E = (10*a[5]**2*b[4] - 10*a[4]*a[5]*b[5] + 4*a[4]**2*b[6]
         + 5*a[3]*a[5]*b[6] - 7*a[3]*a[4]*b[7] + 7*a[3]**2*c**2)
    V = a[5]*H
    I = 3*a[3]**2 - 8*a[2]*a[4] + 20*a[1]*a[5]
    W14 = c**2*I
    U = sp.expand(3*E + 5*V - 7*W14)
    J14 = 10080*(E+V-W14)
    Q4 = (a[5]**3*a[1] - sp.Rational(2,5)*a[2]*a[4]*a[5]**2
          + sp.Rational(3,25)*a[3]*a[4]**2*a[5]
          - sp.Rational(3,125)*a[4]**4)
    A16 = 500*Q4 + 3*q1**2
    F15 = c*a[5]*I
    G = 42*q1*E - 260*q1*V + 7*q4*q2
    K37 = sp.expand(2*q1**2*(q1*vs[1]-q2*vs[0])
                    + q4*(q2*vs[3]-q4*vs[1]))

    checks = {}
    def identity(name, expression):
        assert sp.expand(expression) == 0, name
        checks[name] = True

    identity("P_factorization", P-5*c*a[5]*D16)
    identity("n_factorization", n-25*a[5]**2*D16)
    identity("A16_factorization", A16-25*a[5]**2*I)
    identity("W14_low_form_identity", 4*W14+U-2*V-J14/3360)
    identity("P_U14", P*U+K37/2)
    identity("P_V14", 2800*P*V-q5*n)
    identity("F15_5n", 5*n*F15-P*A16)
    identity("F15_5P", 5*P*F15-n*W14)
    identity("F15_q5", q5*F15-560*V*W14)
    identity("F15_monic_quadratic", 25*F15**2-A16*W14)
    identity("F15_V14_product", 14000*V*F15-q5*A16)
    identity("C15_V14_quadratic", V**2+(E-J14/10080)*V-q5*F15/560)
    identity("F15_P_squared_certificate", P**2*F15
             - n*K37/40-q5*n**2/28000-n*P*J14/67200)
    identity("mixed_cubic_UV2", U*V**2-2*V**3-J14*V**2/3360
             + q5**2*Q4/3920+3*q1**2*q5**2/1960000)

    source_weights = [4]*6+[6]*8+[3]
    source_ell = [i-4 for i in range(6)]+[i-6 for i in range(8)]+[1]
    grades = {}
    for name, expression, weight in [("G22", G, 22), ("F15", F15, 15),
                                      ("E14", E, 14), ("U14", U, 14),
                                      ("V14", V, 14), ("A16", A16, 16),
                                      ("W14", W14, 14)]:
        assert D(expression) == 0, name
        degrees = {(sum(e*w for e,w in zip(mon,source_weights)),
                    sum(e*l for e,l in zip(mon,source_ell)))
                   for mon in sp.Poly(expression, *source, domain=sp.QQ).monoms()}
        assert degrees == {(weight,0)}, (name,degrees)
        grades[name] = {"weight": weight, "ell": 0, "D_zero": True}

    # A separate coefficient computation of the two relevant transvectants.
    x = sp.Symbol("x")
    f = sum(a[i]*x**i for i in range(6))
    f2 = sp.Poly(f**2, x)
    identity("J14_transvectant", J14-independent_top_transvectant(
        [f2.nth(i) for i in range(11)], list(b)+[c**2], 4))
    g = sum(b[i]*x**i for i in range(8))+c**2*x**8
    g2 = sp.Poly(g**2, x)
    M16 = independent_top_transvectant(list(a), [g2.nth(i) for i in range(17)], 5)
    normalized = {a[5]: 1, a[4]: 0, c: 0}
    boundary_checks = {
        "M16_linear_b7": q1*M16-1440*q2*(E-5*V)+288*G*b[7],
        "b6_recovery": 10*q1*b[6]-5*E+25*V+7*q4*b[7],
        "b4_recovery": 10*b[4]-E-q1*b[6],
        "b5_recovery": 50*b[5]-5*q2-21*q1*b[7],
    }
    for name, expression in boundary_checks.items():
        identity("boundary_"+name, expression.subs(normalized))

    # In the S slice, J_(4r+6) is triangular in b_(6-r),...,b8.
    triangular = []
    for r in range(1,7):
        fr = sp.Poly(f.subs({a[5]:1,a[4]:0})**r,x)
        Jr = independent_top_transvectant([fr.nth(i) for i in range(5*r+1)],
                                list(b)+[c**2],r+2)
        expected = sp.Rational(factorial(5*r)*factorial(r+2),factorial(4*r-2))
        assert sp.diff(Jr,b[6-r]) == expected
        assert all(sp.diff(Jr,b[j]) == 0 for j in range(6-r))
        triangular.append({"r": r, "weight": 4*r+6,
                           "leading_variable": "b"+str(6-r),
                           "leading_coefficient": str(expected)})

    points = {}
    examples = {
        "c": {a[5]:1,a[3]:1,b[6]:1},
        "a5": {a[4]:1,a[2]:1,c:1,b[5]:1},
        "D16": {a[5]:1,a[3]:-sp.Rational(2,5),a[2]:sp.Rational(4,25),
                  c:1,b[3]:1,b[4]:1},
    }
    for name, values in examples.items():
        point = {s: values.get(s,0) for s in source}
        points[name] = {key: str(sp.expand(expr).subs(point))
                       for key,expr in {"P":P,"n":n,"q1":q1,"q5":q5,
                                        "q6":q6,"G22":G,"D16":D16,
                                        "E14":E,"V14":V}.items()}
    assert points["c"]["n"] != "0" and points["c"]["G22"] != "0"
    for name in ["a5","D16"]:
        assert points[name]["q1"] != "0" and points[name]["q5"] != "0"
    assert points["D16"]["D16"] == "0" and points["D16"]["q6"] != "0"
    result = {"status":"PASS", "field":"QQ", "full_source_variables":15,
              "scope":"Polynomial identities and nonempty-open witnesses; geometric conclusions proved in the TeX.",
              "identities":checks,"gradings":grades,
              "triangular_J_recovery":triangular,
              "boundary_witnesses":points}
    return result

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path,
                        help='Write the full exact certificate as JSON.')
    args = parser.parse_args()
    context = q5_context()
    report = {
        'q5_normalization_chart': verify_q5_coordinate_recovery(context),
        'q5_residual_families': verify_q5_residual_families(context),
        'c_boundary_and_radical_division': verify_c_boundary_and_radical_division(),
    }
    assert all(item['status'] == 'PASS' for item in report.values())
    if args.output:
        args.output.write_text(json.dumps(report, indent=2)+'\n')
    print(json.dumps({
        'status': 'PASS',
        'q5_generic_coordinates': 13,
        'q5_boundary_coordinates': 12,
        'q5_counterfamilies': 2,
        'c_source_identities': len(report['c_boundary_and_radical_division']['identities']),
        'output': str(args.output) if args.output else None,
        'proof_scope': 'Exact identities and source restrictions; gluing, R1 and intersection are proved in the manuscript.'
    }, indent=2))


if __name__ == '__main__':
    main()
