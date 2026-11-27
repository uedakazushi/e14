#!/usr/bin/env python3
"""Exact bounded indecomposables of the boundary module N over QQ.

For k <= 27, N_k = T_k.  In higher weights we reconstruct N_k from
c^(-27) ker(D: B_(k+81,27) -> B_(k+81,28)); we never replace it by T_k.
The input R generators are rechecked for D-membership, grading, and
spanning in every weight used.  No global generation claim is made.
"""
import argparse, hashlib, json
from functools import lru_cache
from math import gcd, lcm
from pathlib import Path
import sympy as sp
from sympy.polys.matrices import DomainMatrix

W=[1,4,6,7,9,10,12,13,15,16,18,21,24]
ZERO=(0,)*len(W)

@lru_cache(None)
def monomials(k,pos=0):
    if pos==len(W):return ((),) if k==0 else ()
    if k<0:return ()
    return tuple((e,)+m for e in range(k//W[pos]+1)
                 for m in monomials(k-e*W[pos],pos+1))

def mul(p,q):
    out={}
    for a,c in p.items():
        for b,d in q.items():
            m=tuple(x+y for x,y in zip(a,b))
            out[m]=out.get(m,0)+c*d
    return {m:c for m,c in out.items() if c}

def derivative(m):
    out={}
    for j,e in enumerate(m):
        if not e or j in (5,14):continue
        t=list(m);t[j]-=1
        if j==13:t[14]+=2;fac=8
        else:t[j+1]+=1;fac=j+1 if j<6 else j-5
        t=tuple(t);out[t]=out.get(t,0)+e*fac
    return out

def as_t(terms):
    out={}
    for c,m in terms:
        if m[13]:continue
        a=[0]*len(W)
        for i in range(6):a[W.index(16-3*i)]+=m[i]
        for j in range(7):a[W.index(24-3*j)]+=m[6+j]
        a=tuple(a);out[a]=out.get(a,0)+c
    return {m:c for m,c in out.items() if c}

def pivots(polys,mons):
    if not polys:return ()
    lookup={m:i for i,m in enumerate(mons)}
    data={}
    for j,p in enumerate(polys):
        for m,c in p.items():
            if c:data.setdefault(lookup[m],{})[j]=sp.QQ.convert(c)
    return DomainMatrix(data,(len(mons),len(polys)),sp.QQ).rref(method='GJ')[1]


SOURCE_WEIGHTS=[4]*6+[6]*8+[3]
SOURCE_ELL=[i-4 for i in range(6)]+[j-6 for j in range(8)]+[1]
REDUCED_WEIGHTS=[16-3*i for i in range(6)]+[24-3*j for j in range(8)]


@lru_cache(None)
def reduced_monomials(weight,position=0):
    """Enumerate k-3*ell weights, before the uniquely determined c power."""
    if weight<0:return ()
    if position==len(REDUCED_WEIGHTS):return ((),) if weight==0 else ()
    w=REDUCED_WEIGHTS[position]
    return tuple((e,)+m for e in range(weight//w+1)
                 for m in reduced_monomials(weight-e*w,position+1))


def boundary_source_monomials(weight,ell):
    answer=[]
    for m in reduced_monomials(weight):
        c_power=ell-sum(e*h for e,h in zip(m,SOURCE_ELL[:-1]))
        if c_power>=0:answer.append(m+(c_power,))
    return answer


def boundary_hilbert(bound):
    groups=[(W,0,1),
            ([1,2,6,8,10,12,14,16,18,20,22,26,30],28,-1),
            ([2,3,4,10,12,16,18,22,24,28,30,36,42],86,1)]
    answer=[0]*(bound+1)
    for weights,shift,sign in groups:
        a=[1]+[0]*bound
        for w in weights:
            for k in range(w,bound+1):a[k]+=a[k-w]
        for k in range(shift,bound+1):answer[k]+=sign*a[k-shift]
    return answer


@lru_cache(None)
def boundary_basis(weight):
    """Return faithful T images and, above 27, exact polynomial c^27 lifts."""
    if weight<=27:
        return tuple(({m:1},None) for m in monomials(weight)),None
    source=boundary_source_monomials(weight,27)
    target=boundary_source_monomials(weight-3,28)
    assert source==sorted(source)
    basis=[]
    blocks=[]
    for degree in sorted({sum(m[:6]) for m in source}):
        src=[m for m in source if sum(m[:6])==degree]
        dst=[m for m in target if sum(m[:6])==degree]
        lookup={m:i for i,m in enumerate(dst)}
        data={}
        for j,mon in enumerate(src):
            for m,c in derivative(mon).items():
                data.setdefault(lookup[m],{})[j]=sp.QQ.convert(c)
        matrix=DomainMatrix(data,(len(dst),len(src)),sp.QQ)
        reduced,pivot_columns=matrix.rref(method='GJ')
        rows=reduced.to_dod()
        pivot_set=set(pivot_columns)
        free=[j for j in range(len(src)) if j not in pivot_set]
        assert all(src[j][13]==0 for j in free)
        for j in free:
            vector={j:sp.QQ.one}
            for i,pivot in enumerate(pivot_columns):
                coefficient=rows.get(i,{}).get(j,0)
                if coefficient:vector[pivot]=-coefficient
            denominator=lcm(*(int(c.denominator) for c in vector.values()))
            integers={i:int(c*denominator) for i,c in vector.items()}
            divisor=gcd(*integers.values())
            sign=1 if integers[min(integers)]>0 else -1
            terms=[(sign*c//divisor,list(src[i])) for i,c in sorted(integers.items())]
            dp={}
            for coefficient,mon in terms:
                assert sum(e*w for e,w in zip(mon,SOURCE_WEIGHTS))==weight+81
                assert sum(e*h for e,h in zip(mon,SOURCE_ELL))==27
                for m,c in derivative(mon).items():
                    dp[m]=dp.get(m,0)+coefficient*c
            assert not any(dp.values())
            image=as_t(terms)
            assert image
            assert all(sum(e*w for e,w in zip(m,W))==weight for m in image)
            basis.append((image,terms))
        blocks.append({'quintic_degree':degree,'source':len(src),'target':len(dst),
                       'rank_D':len(pivot_columns),'kernel_dimension':len(free)})
    assert len(basis)==boundary_hilbert(weight)[weight]
    assert len(pivots([p for p,_ in basis],monomials(weight)))==len(basis)
    certificate={'weight':weight,'source_weight':weight+81,'source_ell':27,
                 'source_count':len(source),'target_count':len(target),
                 'kernel_dimension':len(basis),'blocks':blocks,
                 'D_and_gradings_reverified':True,'T_injection_reverified':True}
    return tuple(basis),certificate

def hilbert(K):
    groups=[([1,4,6,7,9,10,12,13,15,16,18,21,24],0,1),
            ([1,2,6,8,10,12,14,16,18,20,22,26,30],1,-1),
            ([2,3,4,10,12,16,18,22,24,28,30,36,42],5,1)]
    h=[0]*(K+1)
    if K>=3:h[3]=1
    for weights,shift,sgn in groups:
        a=[1]+[0]*K
        for w in weights:
            for k in range(w,K+1):a[k]+=a[k-w]
        for k in range(shift,K+1):h[k]+=sgn*a[k-shift]
    return h

def products(gens,k,start=0):
    if k==0:return [{ZERO:1}]
    ans=[]
    for j in range(start,len(gens)):
        w,p=gens[j]
        if w<=k:
            ans.extend(mul(p,q) for q in products(gens,k-w,j))
    return ans

def verify_explicit_boundary_classes(result):
    """Certify short bases of ker(rho) in the weight-45..48 quotients.

    Compare with the QQ quotient representatives already computed above;
    then check the exact Laurent poles in the S chart.  This is a change
    of basis in finite weights, not a claim of complete module generation.
    """
    X,Y,Z,V=sp.symbols('X Y Z W')
    t1,t4,t6,t9=sp.symbols('t1 t4 t6 t9')
    z,s2,s6,s10=sp.symbols('z s2 s6 s10')
    alpha,beta=sp.symbols('alpha beta')
    to_chart={X:t1,Y:-t4/5,Z:-t6/28,V:t9/112}
    to_source={X:1/z,Y:s2/z**2,Z:s2**2/z**2-s6/28,
               V:s2**3/z**3-3*s6*s2/(56*z)+s10*z/112}
    to_surface={X:alpha,Y:alpha*beta,Z:beta**2,V:beta**3}
    factors={10:Y*Z-X*V,13:Y*V-X*Z**2}
    expected={10:s6*s2/(56*z**2)-s10/112,
              13:s6*s2**2/(56*z**3)+(7*s10*s2-s6**2)/(784*z)}
    for d,p in factors.items():
        assert sp.expand(p.subs(to_source,simultaneous=True)-expected[d])==0
        assert sp.expand(p.subs(to_surface,simultaneous=True))==0

    def chart_polynomial(p):
        terms=sp.Poly(sp.expand(p.subs(to_chart,simultaneous=True)),
                      t1,t4,t6,t9,domain=sp.QQ).as_dict()
        answer={}
        for exponents,c in terms.items():
            m=[0]*len(W)
            for j,e in zip((0,1,2,4),exponents):m[j]=e
            answer[tuple(m)]=c
        return answer

    reports=[]
    for k in range(45,49):
        if k>result['bound']:continue
        row=result['rows'][k]
        pairs=[(i,(k-i)//3) for i in range(k%3,28,3)
               if (k-i)//3>=0 and i+(k-i)//3<=27]
        forms=[]
        for i,j in pairs:
            assert j>=2
            forms.append(X**i*Z**(j//2) if j%2==0
                         else X**i*Z**((j-3)//2)*V)
        specifications=[]
        for d in ((13,10) if k==45 else (10,13)):
            zmax=(k-d)//6
            for r,zp in enumerate(range(zmax,-1,-1)):
                xp=k-d-6*zp
                if xp+2*zp+(2 if d==10 else 3)<=27:
                    specifications.append((xp,zp,d,r))
        extra=[]
        for xp,zp,d,r in specifications:
            p=X**xp*Z**zp*factors[d]
            assert sp.expand(p.subs(to_surface,simultaneous=True))==0
            laurent=sp.expand(p.subs(to_source,simultaneous=True))
            pole=-min(int(term.as_powers_dict().get(z,0))
                      for term in sp.Add.make_args(laurent))
            assert pole==xp+2*zp+(2 if d==10 else 3)
            assert pole<=27
            sp.Poly(sp.expand(z**27*laurent),z,s2,s6,s10,domain=sp.QQ)
            forms.append(p)
            extra.append({'factor_weight':d,'r':r,'X_power':xp,
                          'Z_power':zp,'pole_order':pole,
                          'H6_multiplicity_after_Phi168':27-pole})
        explicit=[chart_polynomial(p) for p in forms]
        assert all(sum(e*w for e,w in zip(m,W))==k
                   for p in explicit for m in p)
        original=[{tuple(m):sp.Rational(c) for c,m in r['T_terms']}
                  for r in row['representatives_R']]
        dimension=row['indecomposables_R']
        assert len(pairs)==row['unstable_image_dimension']
        assert len(explicit)==dimension
        mons=monomials(k)
        assert len(pivots(original,mons))==dimension
        assert len(pivots(explicit,mons))==dimension
        assert len(pivots(original+explicit,mons))==dimension
        reports.append({'weight':k,'quotient_dimension':dimension,
                        'surface_representatives':[{'i':i,'j':j} for i,j in pairs],
                        'kernel_classes':extra,'basis_change_verified_over':'QQ',
                        'source_poles_verified':True,'rho_kernel_verified':True})
    return {'coordinates':'X=t1, Y=-t4/5, Z=-t6/28, W=t9/112',
            'factors':{'V10':'Y*Z-X*W','V13':'Y*W-X*Z**2'},'weights':reports}

def calculate(input_path,K):
    assert K>=0
    raw=Path(input_path).read_bytes()
    source=json.loads(raw)
    gens=[]
    for g in source['generators']:
        if g['weight']>K:continue
        dp={}
        terms=[(sp.Rational(c),m) for c,m in g['terms']]
        for c,m in terms:
            assert sum(e*w for e,w in zip(m,SOURCE_WEIGHTS))==g['weight']
            assert sum(e*w for e,w in zip(m,SOURCE_ELL))==0
            for mon,d in derivative(m).items():dp[mon]=dp.get(mon,0)+c*d
        assert not any(dp.values())
        polynomial=as_t(terms)
        assert all(sum(e*w for e,w in zip(m,W))==g['weight'] for m in polynomial)
        gens.append((g['weight'],polynomial))
    # Establish completeness of the supplied R generators in every weight used.
    hr=hilbert(K)
    for k in range(K+1):
        assert len(pivots(products(gens,k),monomials(k)))==hr[k],k
    print('Input R generators: derivative, grading, and exact spanning checks PASS',flush=True)
    even_gens=[(w,p) for w,p in gens if not w%2]
    odd_gens=[(w,p) for w,p in gens if w%2]
    even_gens += [(w+v,mul(p,q)) for i,(w,p) in enumerate(odd_gens)
                  for v,q in odd_gens[i:] if w+v<=K]
    expected=boundary_hilbert(K)
    result=[]
    certificates=[]
    for k in range(K+1):
        mons=monomials(k)
        nbasis,certificate=boundary_basis(k)
        np=[p for p,_ in nbasis]
        assert len(nbasis)==expected[k]
        if certificate is not None:certificates.append(certificate)
        columns=[]
        even_columns=[]
        for w,p in gens:
            if w<=k:
                columns.extend(mul(p,q) for q,_ in boundary_basis(k-w)[0])
        for w,p in even_gens:
            if w<=k:
                even_columns.extend(mul(p,q) for q,_ in boundary_basis(k-w)[0])
        r_pivots=pivots(columns+np,mons)
        e_pivots=pivots(even_columns+np,mons)
        # These equalities also verify that the products lie in the actual N_k.
        assert len(r_pivots)==len(e_pivots)==len(nbasis)
        rank=sum(j<len(columns) for j in r_pivots)
        erank=sum(j<len(even_columns) for j in e_pivots)
        r_indices=[j-len(columns) for j in r_pivots if j>=len(columns)]
        e_indices=[j-len(even_columns) for j in e_pivots if j>=len(even_columns)]
        def representative(j):
            polynomial,terms=nbasis[j]
            record={'T_terms':[[int(c),list(m)] for m,c in sorted(polynomial.items())]}
            if terms is None:
                assert len(polynomial)==1
                record['T_monomial']=list(next(iter(polynomial)))
                record['membership']='N_k=T_k for k<=27'
            else:
                record['c27_source_terms']=terms
                record['membership']='D-invariant polynomial lift of bidegree (k+81,27)'
            return record
        image_dim=sum(1 for j in range(28) for i in range(28-j)
                      if (i,j)!=(0,1) and i+3*j==k)
        row={'weight':k,'dimension_T':len(mons),'dimension_N':len(nbasis),
             'rank_Rplus_N':rank,'rank_Reven_plus_N':erank,
             'indecomposables_R':len(nbasis)-rank,
             'indecomposables_Reven':len(nbasis)-erank,
             'unstable_image_dimension':image_dim,
             'representatives_R':[representative(j) for j in r_indices],
             'representatives_Reven':[representative(j) for j in e_indices]}
        if k<=27:
            row['representative_monomials']=[list(next(iter(nbasis[j][0]))) for j in r_indices]
        assert row['indecomposables_R']>=image_dim
        result.append(row)
        print({a:b for a,b in row.items() if not a.startswith('representative')},flush=True)
    extra=sum(r['indecomposables_R']-r['unstable_image_dimension'] for r in result)
    even_extra=sum(r['indecomposables_Reven']-r['unstable_image_dimension']
                   for r in result if r['weight']%2==0)
    odd_extra=sum(r['indecomposables_Reven']-r['unstable_image_dimension']
                  for r in result if r['weight']%2)
    answer={'bound':K,'T_weights':W,'exact_over':'QQ',
            'input_sha256':hashlib.sha256(raw).hexdigest(),
            'input_spanning_verified':True,'source_membership_reverified':True,
            'boundary_kernel_certificates':certificates,
            'products_in_N_verified':True,'complete_module_generation':False,
            'rows':result,'global_lower_bound_R':405+extra,
            'global_lower_bound_even':196+even_extra,
            'global_lower_bound_odd':209+odd_extra}
    if K>=45:answer['explicit_boundary_classes']=verify_explicit_boundary_classes(answer)
    return answer

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--invariants',required=True,type=Path)
    ap.add_argument('--max-weight',type=int,default=27)
    ap.add_argument('--output',type=Path)
    args=ap.parse_args()
    res=calculate(args.invariants,args.max_weight)
    if args.output:args.output.write_text(json.dumps(res,indent=2)+'\n')
    print({k:v for k,v in res.items() if k not in ('rows','boundary_kernel_certificates')},flush=True)

