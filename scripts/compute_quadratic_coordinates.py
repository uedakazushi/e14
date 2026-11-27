#!/usr/bin/env python3
"""Exact quadratic coordinates and boundary denominator orders for E14.

The coefficient field is QQ(q1,...,q7,u1,u2,u3,u4,u6,u7).
Denominators are powers of P=q1*u4-q4*u1 and n=2*q1**3-q4**2.
Polynomial exact division, rather than generic rational-function gcds,
keeps the computation small and records exact reduced denominator orders.
The q5 order is computed by locally nilpotent differentiation on a second
big cell.  All three orders are valuations of coefficient functions in
Frac(S3), not valuations of the full element in the extension Frac(R).

The input is the small generator JSON from compute_even_module.py, not
the much larger presentation/syzygy output.  This program verifies source
D-membership and gradings, all thirteen reconstruction identities, and
both quadratic basis representations.  It does not prove that the supplied
generators generate R in every weight or provide its global presentation.
"""
import argparse
from collections import defaultdict
from datetime import date
import hashlib
import json
from functools import lru_cache
from pathlib import Path
from time import monotonic
import sympy as sp
from sympy.polys.rings import ring
from compute_boundary_module import derivative

poly, q1,q2,q3,q4,q5,q6,q7,u1,u2,u3,u4,u6,u7 = ring(
    'q1,q2,q3,q4,q5,q6,q7,u1,u2,u3,u4,u6,u7',sp.QQ)
P=q1*u4-q4*u1
n=2*q1**3-q4**2
d=q4*u4-2*q1**2*u1

def q5_valuation(polynomial):
    """Exact order at the global prime (q5), using the q1 big cell.

    Write numerator=sum(q5**j*f_j), delta=sum(q_i*d/du_i), i!=5.
    There u_i=v_i-q_i*v5/q5, v1=0.  The leading coefficients
    delta**m(f_j) are delta-invariant, so their v1=0 restrictions
    are nonzero.  At a fixed q5 order, different j have different
    powers of the independent v5 and cannot cancel.
    """
    if not polynomial:return None
    blocks={}
    for exponent,coefficient in polynomial.items():
        j=exponent[4];exponent=list(exponent);exponent[4]=0
        blocks.setdefault(j,{})[tuple(exponent)]=coefficient
    orders=[]
    for j,terms in blocks.items():
        f=poly.from_dict(terms);order=0
        while True:
            derivative=sum((q*f.diff(u) for q,u in
                            zip([q1,q2,q3,q4,q6,q7],[u1,u2,u3,u4,u6,u7])),poly.zero)
            if not derivative:break
            f=derivative;order+=1
        orders.append(j-order)
    return min(orders)

@lru_cache(None)
def pp(k):return P**k
@lru_cache(None)
def nn(k):return n**k

class Fraction:
    __slots__=('num','p','n')
    def __init__(self,num=0,p=0,n=0):
        num=poly(num)
        if not num:p=n=0
        for fac,key in [(P,'p'),(globals()['n'],'n')]:
            exponent=p if key=='p' else n
            while exponent:
                quot,rem=num.div(fac)
                if rem:break
                num=quot;exponent-=1
            if key=='p':p=exponent
            else:n=exponent
        self.num,self.p,self.n=num,p,n
    def __add__(self,other):
        other=scalar(other);p=max(self.p,other.p);n=max(self.n,other.n)
        return Fraction(self.num*pp(p-self.p)*nn(n-self.n)
                        +other.num*pp(p-other.p)*nn(n-other.n),p,n)
    __radd__=__add__
    def __neg__(self):return Fraction(-self.num,self.p,self.n)
    def __sub__(self,other):return self+-scalar(other)
    def __rsub__(self,other):return scalar(other)+-self
    def __mul__(self,other):
        other=scalar(other)
        return Fraction(self.num*other.num,self.p+other.p,self.n+other.n)
    __rmul__=__mul__
    def __truediv__(self,other):return self*sp.QQ(1,other)
    def __pow__(self,k):
        assert k>=0
        return Fraction(self.num**k,self.p*k,self.n*k)
    def __bool__(self):return bool(self.num)
    def __eq__(self,other):
        other=scalar(other)
        return self.p==other.p and self.n==other.n and self.num==other.num
    def record(self):
        valuation=q5_valuation(self.num)
        return {'P_order':self.p,'n_order':self.n,'numerator_terms':len(self.num),
                'q5_valuation':valuation,'q5_pole_order':max(0,-valuation) if valuation is not None else 0,
                'numerator':str(self.num.as_expr())}
    def expression(self):return self.num.as_expr()/(P.as_expr()**self.p*n.as_expr()**self.n)

def scalar(x):return x if isinstance(x,Fraction) else Fraction(x)

A5=Fraction(n/5,1)
A4=Fraction(d/2,1)
A3=Fraction((2*q1*u1**2-u4**2)/2,1)
iA5=Fraction(5*P,0,1)
A2=(u1+A3*A4)*iA5/5
alpha=30*A5/7
beta=72*A4**2*iA5/5-12*A3
gamma=6*A4*(q2+56*A2)*iA5/5-A5*q3/14-u2
minus_b=-beta*iA5*sp.QQ(7,30)
minus_c=-gamma*iA5*sp.QQ(7,30)

class Pair:
    __slots__=('a','b')
    def __init__(self,a=0,b=0):self.a,self.b=scalar(a),scalar(b)
    def __add__(self,other):
        other=pair(other);return Pair(self.a+other.a,self.b+other.b)
    __radd__=__add__
    def __neg__(self):return Pair(-self.a,-self.b)
    def __sub__(self,other):return self+-pair(other)
    def __rsub__(self,other):return pair(other)+-self
    def __mul__(self,other):
        other=pair(other);cross=self.b*other.b
        return Pair(self.a*other.a+cross*minus_c,
                    self.a*other.b+self.b*other.a+cross*minus_b)
    __rmul__=__mul__
    def __truediv__(self,other):return self*sp.QQ(1,other)
    def __pow__(self,k):
        assert k>=0
        value=Pair(1);base=self
        while k:
            if k&1:value=value*base
            k//=2
            if k:base=base*base
        return value
    def __eq__(self,other):
        other=pair(other);return self.a==other.a and self.b==other.b
    def record(self):return {'constant':self.a.record(),'linear':self.b.record()}
    def z_basis(self):
        inv_n2=Fraction(1,0,2)
        return Pair(self.a-7*self.b*(d**2+q1*P**2)*inv_n2,self.b*inv_n2/30)

def pair(x):return x if isinstance(x,Pair) else Pair(x)

def coordinates():
    B=Pair(0,1);a={5:Pair(A5),4:Pair(A4),3:Pair(A3),2:Pair(A2)}
    b={6:B}
    b[5]=(q2+56*a[2]+12*a[4]*B)*iA5/10
    b[4]=(q3-60*B**2)/224
    b[3]=(-u3-20*b[5]*B)/280
    a[1]=(q5/sp.QQ(560)-3*a[3]*B+2*a[4]*b[5]-2*a[5]*b[4])/28
    a[0]=(5*a[5]*b[3]-4*a[4]*b[4]+5*a[3]*b[5]-10*a[2]*B-q6*iA5/4)/280
    b[2]=(5*b[5]**2-12*b[4]*B-u6*iA5**2)/56
    b[1]=(q7/sp.QQ(4)+8*b[4]*b[5]-36*b[3]*B)/784
    b[0]=(u7-6*B**4-112*b[5]**2*B+224*b[4]*B**2)/175616
    return [a[i] for i in range(6)]+[b[i] for i in range(7)]+[Pair(0),Pair(1)]

def verify_coordinates(coords):
    """All thirteen algebraically independent chart functions round-trip."""
    a=coords[:6];b=coords[6:13];B=b[6]
    recovered=[
        2*a[4]**2-5*a[3]*a[5],
        -56*a[2]-12*a[4]*B+10*a[5]*b[5],
        224*b[4]+60*B**2,
        25*a[2]*a[5]**2-15*a[3]*a[4]*a[5]+4*a[4]**3,
        560*(28*a[1]+3*a[3]*B-2*a[4]*b[5]+2*a[5]*b[4]),
        4*a[5]*(5*a[5]*b[3]-4*a[4]*b[4]+5*a[3]*b[5]-10*a[2]*B-280*a[0]),
        4*(-8*b[4]*b[5]+36*b[3]*B+784*b[1]),
        5*a[2]*a[5]-a[3]*a[4],
        2*(-6*a[3]*B+6*a[4]*b[5]-8*a[5]*b[4]),
        -4*(70*b[3]+5*b[5]*B),
        -2*(5*a[2]*a[4]*a[5]-5*a[3]**2*a[5]+a[3]*a[4]**2),
        a[5]**2*(5*b[5]**2-12*b[4]*B-56*b[2]),
        6*B**4+112*b[5]**2*B-224*b[4]*B**2+175616*b[0]]
    assert all(x==y for x,y in zip(recovered,poly.gens))
    return True

def verify_weight(value,weight):
    ws=[8,10,12,12,13,17,21,11,13,15,15,20,24]
    for coeff,w in [(value.a,weight),(value.b,weight-6)]:
        assert all(sum(e*k for e,k in zip(exponent,ws))==w+23*coeff.p+24*coeff.n
                   for exponent in coeff.num)

def common_denominator(basis):
    """Exponents of q5,P,n in the least common coefficient denominator."""
    return [max(c[key] for c in basis.values())
            for key in ['q5_pole_order','P_order','n_order']]


def verify_source(generator):
    differentiated=defaultdict(int)
    weights=[4]*6+[6]*8+[3]
    ell=list(range(-4,2))+list(range(-6,2))+[1]
    for coefficient,exponent in generator['terms']:
        assert isinstance(coefficient,int) and len(exponent)==15
        assert all(isinstance(e,int) and e>=0 for e in exponent)
        assert sum(e*w for e,w in zip(exponent,weights))==generator['weight']
        assert sum(e*w for e,w in zip(exponent,ell))==0
        for monomial,factor in derivative(tuple(exponent)).items():
            differentiated[monomial]+=coefficient*factor
    assert not any(differentiated.values()),('source D membership',generator['name'])


def short_examples():
    """Short formulas in the normalization used by the bounded certificates."""
    Q=q2+56*A2;s,t=minus_b,minus_c
    C18=120*s*t+21*(Q**2+144*A4**2*t)*iA5**2/10-28*u6*iA5**2
    D18=120*(s**2+t)-sp.QQ(3,2)*q3+21*(24*Q*A4+144*A4**2*s)*iA5**2/10
    return {
        'F14_1':Pair(7*A3**2-A4*Q/4-5*A5*u2/8,q1/2),
        'F14_2':Pair(Fraction(-(2*q1**2*(q1*u2-q2*u1)+q4*(q2*u4-q4*u2))/2,1)),
        'F14_3':Pair(Fraction(q5*n/2800,1)),
        'F16_1':Pair(Fraction(-(2*q1**2*(q1*u3-q3*u1)+q4*(q3*u4-q4*u3))/4,1)),
        'F18_2':Pair(C18,D18),
        'F18_6':Pair(Fraction(q6*n/20,1)),
        'F19_1':Pair(Fraction(5*P*u6,0,1)),
        'F20_1':Pair(u6),'F22_1':Pair(Fraction(q7*n/20,1)),
        'F24_3':Pair(u7)}


def verify_conjugation_obstruction():
    """The field involution sends E14 outside the polynomial T chart."""
    from verify_plucker import construct_source
    a,b,c,q,v,_=construct_source()
    sl={c:1,b[7]:0}
    x=q[0].subs(sl);Q2=q[1].subs(sl);U2=v[1].subs(sl)
    r0=7*a[3]**2-a[4]*(Q2+56*a[2])/4-5*a[5]*U2/8
    alpha_source=sp.Rational(30,7)*a[5]
    beta_source=sp.Rational(72,5)*a[4]**2/a[5]-12*a[3]
    assert sp.cancel(beta_source/alpha_source
                     -14*(4*a[4]**2+x)/(25*a[5]**2))==0
    cleared=sp.expand(50*a[5]**2*r0-7*x*(4*a[4]**2+x))
    sp.Poly(r0,*(a+b[:7]),domain=sp.QQ)  # raises if a coordinate denominator remains
    assert sp.expand(cleared.subs(a[5],0)+84*a[4]**4)==0
    return {'chart':'normalized T coordinates c=1,b7=0',
            'trace_formula':'Tr(E14)=2*r0-7*q1*(4*a4^2+q1)/(25*a5^2)',
            'cleared_trace_mod_a5':'25*a5^2*Tr(E14) mod a5 = -84*a4^4',
            'exact_pole_order':2,'source_identity_verified':True,
            'consequence':'The involution of Frac(R)/Frac(S3) does not preserve R.'}


def calculate(input_path,maximum,progress=True):
    start=monotonic()
    raw=input_path.read_bytes();data=json.loads(raw)
    expected=[f'f{i}' for i in range(6)]+[f'g{i}' for i in range(8)]+['c']
    assert data['variables']==expected
    bound=max(row['weight'] for row in data['dimensions'])
    if maximum>bound:
        raise ValueError(f'Input covers weight {bound}, requested {maximum}.')
    selected=[g for g in data['generators'] if g['weight']<=maximum]
    for generator in selected:verify_source(generator)
    coords=coordinates();verified=verify_coordinates(coords)
    conjugation_obstruction=verify_conjugation_obstruction()
    if progress:
        print({'phase':'coordinates','seconds':round(monotonic()-start,3),
               'coordinate_round_trip_verified':verified},flush=True)
    @lru_cache(None)
    def monomial(exponent):
        if exponent[13]:return Pair(0)
        value=Pair(1)
        for i,e in enumerate(exponent):
            if e:value=value*coords[i]**e
        return value
    rows=[];examples=short_examples();examples_verified=[]
    for generator in selected:
        begin=monotonic();value=Pair(0)
        for coefficient,exponent in generator['terms']:
            value+=coefficient*monomial(tuple(exponent))
        verify_weight(value,generator['weight'])
        if generator['name'] in examples:
            assert value==examples[generator['name']],('short formula',generator['name'])
            examples_verified.append(generator['name'])
        zb=value.z_basis()
        assert Pair(zb.a)+Pair(210*(d**2+q1*P**2),30*n**2)*zb.b==value
        row={'name':generator['name'],'weight':generator['weight'],
             'B_basis':value.record(),'Z54_basis':zb.record(),
             'in_fraction_field_S3':not bool(value.b),
             'seconds':round(monotonic()-begin,3)}
        row['B_common_denominator']=common_denominator(row['B_basis'])
        row['Z54_common_denominator']=common_denominator(row['Z54_basis'])
        constant,linear=row['Z54_basis']['constant'],row['Z54_basis']['linear']
        y_q5=max(constant['q5_pole_order'],
                 max(0,1-linear['q5_valuation']) if linear['q5_valuation'] is not None else 0)
        row['Y67_common_denominator']=[y_q5]+row['Z54_common_denominator'][1:]
        rows.append(row)
        if progress:
            print({k:row[k] for k in ['name','weight','B_common_denominator',
                                     'Z54_common_denominator','in_fraction_field_S3','seconds']},flush=True)
    return {'field':'QQ','input_sha256':hashlib.sha256(raw).hexdigest(),
            'coefficient_variables':list(map(str,poly.symbols)),
            'P':str(P),'n':str(n),'d':str(d),
            'basis_equation':'B^2=minus_c+minus_b*B',
            'minus_c':minus_c.record(),'minus_b':minus_b.record(),
            'Z54':'30*n^2*B+210*(d^2+q1*P^2)',
            'source_D_and_gradings_verified':True,
            'coordinate_round_trip_verified':verified,
            'all_weights_and_Z54_basis_changes_verified':True,
            'short_normalized_examples_verified':examples_verified,
            'conjugation_obstruction':conjugation_obstruction,
            'denominator_order':'q5,P,n; rational constants are units',
            'scope':'Exact reduced coefficient denominators at the three global primes q5,P,n. '
                    'The q5 order is computed by locally nilpotent differentiation on the q1 big cell. '
                    'These are coefficient denominators in the selected quadratic basis, not a claim about the divisor of the full algebraic element. '
                    'Completeness of the supplied generator list is an input, not proved here.',
            'maximum_weight':maximum,'rows':rows,'seconds':round(monotonic()-start,3)}


def write_summary(result,path):
    rows=result['rows']
    lines=['# 二次座標と境界分母',f"\n{date.today().isoformat()} / exact QQ certificate\n",
           f"入力 SHA256: `{result['input_sha256']}`\n",
           f"重さ {result['maximum_weight']} 以下の入力生成元 {len(rows)} 個。"
           f"うち Frac(S3) に属する元は {sum(r['in_fraction_field_S3'] for r in rows)} 個。\n",
           '各三組は係数の最小共通分母 q5^a P^b n^c の指数 (a,b,c)。'
           'S3 の素因子に沿う係数の付値であり、R の元全体の因子や全生成性とは区別する。\n',
           '| 生成元 | 重さ | 基底 (1,B) | 基底 (1,Z54) | 基底 (1,Y67) | Frac(S3) 内 |',
           '| --- | ---: | --- | --- | --- | --- |']
    for row in rows:
        profiles=[str(tuple(row[key])) for key in
                  ['B_common_denominator','Z54_common_denominator','Y67_common_denominator']]
        lines.append(f"| {row['name']} | {row['weight']} | "+' | '.join(profiles)
                     +f" | {'yes' if row['in_fraction_field_S3'] else 'no'} |")
    lines+=['','源 D 不変性・二重次数・13座標の復元・全重さ・Z54基底変更をQQで検証。',
            'q5付値は本文の局所冪零導分の補題、P,n付値は多項式の正確な除算による。',
            '全係数は --output で再生成できる。']
    path.write_text('\n'.join(lines)+'\n')


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--generators','--invariants',dest='generators',type=Path,required=True,
                        help='Generator JSON from compute_even_module.py or compute_invariants.py.')
    parser.add_argument('--max-weight',type=int,default=24)
    parser.add_argument('--output',type=Path,help='Optional full exact coefficient JSON.')
    parser.add_argument('--summary',type=Path,help='Optional compact Markdown profile table.')
    parser.add_argument('--quiet',action='store_true')
    args=parser.parse_args()
    result=calculate(args.generators,args.max_weight,not args.quiet)
    if args.output:
        temporary=args.output.with_name(args.output.name+'.tmp')
        with temporary.open('w') as stream:
            json.dump(result,stream,indent=2);stream.write('\n')
        temporary.replace(args.output)
    if args.summary:write_summary(result,args.summary)
    rows=result['rows']
    print(json.dumps({'maximum_weight':result['maximum_weight'],'generators':len(rows),
                      'in_fraction_field_S3':sum(r['in_fraction_field_S3'] for r in rows),
                      'seconds':result['seconds']},sort_keys=True))

if __name__=='__main__':main()

