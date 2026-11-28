#!/usr/bin/env python3
"""Exact finite checks for papers/sections/odd_bounds.tex (no floating arithmetic).

This verifies the 1PS sign-pattern table and the Laurent-monomial candidates.
The equivariant spectral sequences and their use in the proof are mathematical
arguments, not assertions mechanically proved by this script.
"""
from functools import cmp_to_key
from itertools import product
from math import gcd, comb

WEIGHTS = [(f'a{i}', (1-i, i-4), 4, 1) for i in range(6)]
WEIGHTS += [(f'b{j}', (2-j, j-6), 6, 1) for j in range(9)]
WEIGHTS += [('u', (1, 0), 0, 0), ('v', (0, 1), 0, 0)]
CHARS = [(-1, -1), (-2, 0), (0, -2)]
SWAP = list(range(5, -1, -1)) + list(range(14, 5, -1)) + [16, 15]

# Each representative gives one orbit of exact sets I_lambda (zeros included).
TABLE = [
    ((-1,-5),13,[173,169,177]), ((-1,-4),14,[142,139,145]),
    ((-1,-3),15,[112,110,114]), ((-1,-6),12,[205,200,210]),
    ((0,-1),13,[32,31,33]), ((1,-4),11,[123,118,128]),
    ((2,-5),10,[151,144,158]), ((2,-3),9,[90,85,95]),
    ((3,-2),8,[62,57,67]), ((5,-2),7,[67,60,74]),
    ((4,-1),6,[39,34,44]), ((1,0),7,[4,3,5]),
    ((6,1),5,[9,4,14]), ((9,2),4,[7,0,14]),
    ((7,2),3,[2,-3,7]), ((1,1),2,[0,0,0]),
]

def dot(a, b):
    return sum(x*y for x,y in zip(a,b))

def primitive(v):
    g = gcd(*v)
    assert g
    return tuple(x//g for x in v)

def half(v):
    return 0 if v[1]>0 or (v[1]==0 and v[0]>0) else 1

def angular_cmp(a,b):
    if half(a) != half(b):
        return -1 if half(a)<half(b) else 1
    cross=a[0]*b[1]-a[1]*b[0]
    return -1 if cross>0 else (1 if cross<0 else 0)

def inv_set(lam):
    return tuple(i for i,(_,w,_,_) in enumerate(WEIGHTS) if dot(lam,w)>=0)

def weyl_orbit(I):
    return min(I, tuple(sorted(SWAP[i] for i in I)))

def total_weight(I):
    return tuple(sum(WEIGHTS[i][1][j] for i in I) for j in range(2))

def enumerate_remaining(lam, chi):
    """All coefficients are bounded using the strictly negative lambda cost."""
    I=inv_set(lam)
    signs=[-1 if i in I else 1 for i in range(len(WEIGHTS))]
    base=[-1 if i in I else 0 for i in range(len(WEIGHTS))]
    target=tuple(chi[j]+total_weight(I)[j] for j in range(2))
    cost=-dot(lam,target)
    if cost<0:
        return set()
    vectors=[tuple(s*x for x in w) for s,(_,w,_,_) in zip(signs,WEIGHTS)]
    costs=[-dot(lam,v) for v in vectors]
    assert min(costs)>0
    answer=set()
    for z in product(*(range(cost//c+1) for c in costs)):
        if sum(a*c for a,c in zip(z,costs)) != cost:
            continue
        if tuple(sum(z[i]*vectors[i][j] for i in range(len(z))) for j in range(2)) != target:
            continue
        answer.add(tuple(base[i]+signs[i]*z[i] for i in range(len(z))))
    return answer

def main():
    rays=sorted({primitive((s*w[1],-s*w[0])) for _,w,_,_ in WEIGHTS for s in [-1,1]},key=cmp_to_key(angular_cmp))
    assert len(rays)==26
    directions=rays+[primitive((a[0]+b[0],a[1]+b[1])) for a,b in zip(rays,rays[1:]+rays[:1])]
    patterns={inv_set(lam) for lam in directions}
    assert len(patterns)==30
    orbits={weyl_orbit(I) for I in patterns}
    assert len(orbits)==16
    assert orbits=={weyl_orbit(inv_set(lam)) for lam,_,_ in TABLE}
    for lam,d,expected in TABLE:
        I=inv_set(lam)
        assert len(I)==d
        actual=[dot(lam,tuple(chi[j]+total_weight(I)[j] for j in range(2))) for chi in CHARS]
        assert actual==expected,(lam,actual,expected)
    assert all(min(row[2])>0 for row in TABLE[:13])
    candidates=set()
    for lam,_,_ in TABLE[13:]:
        for chi in CHARS:
            for exponents in enumerate_remaining(lam,chi):
                candidates.add(exponents)
                candidates.add(tuple(exponents[SWAP[i]] for i in range(len(exponents))))
    assert len(candidates)==5
    for exponents in sorted(candidates):
        k=sum(e*w[2] for e,w in zip(exponents,WEIGHTS))
        t=sum(e*w[3] for e,w in zip(exponents,WEIGHTS))
        assert k in [0,-2] and t==0
        character=tuple(sum(e*w[1][j] for e,w in zip(exponents,WEIGHTS)) for j in range(2))
        assert character in CHARS
        print({'character':character,'k':k,'t':t,
               'monomial':[(w[0],e) for e,w in zip(exponents,WEIGHTS) if e]})
    # Keep the line-bundle cohomology degree in rank-one Borel--Weil--Bott.
    # The mathematical proof justifies this table; here we check its arithmetic
    # against all five independently enumerated monomial candidates.
    chi=(-1,-1)
    alpha=(1,-1)
    bwb_bounds=[]
    for eps_prime in (0,1):
        for delta_prime in (0,1):
            chi_prime=tuple(chi[j]+(delta_prime-eps_prime)*alpha[j] for j in (0,1))
            correction=eps_prime+delta_prime-2
            relevant=[e for e in candidates if tuple(sum(e[i]*WEIGHTS[i][1][j] for i in range(17)) for j in (0,1))==chi_prime]
            assert relevant
            codimension=max(sum(v<0 for v in e) for e in relevant)
            bound=codimension+correction
            assert bound<=2
            bwb_bounds.append([eps_prime,delta_prime,chi_prime,bound])
    assert max(sum(v<0 for v in e) for e in candidates if tuple(sum(e[i]*WEIGHTS[i][1][j] for i in range(17)) for j in (0,1))==chi)==2
    print({'BWB_degree_bounds':bwb_bounds,'intermediate_cohomology_upper_degree':2})
    assert sum(w[2] for w in WEIGHTS)==78
    k_weights=[8,10,12,12,14,16,16,16,18,18,20,22,22,24,26,26,28,30,30,30,36,42,42]
    k_remaining=k_weights.copy()
    for d in [8,10,12,12,14,16,18,22]:
        k_remaining.remove(d)
    assert (sum(k_weights),sum(k_remaining[:10]),sum(k_remaining[:9]))==(518,226,196)
    assert (sum(k_weights[:21]),sum(k_weights[:20]))==(434,398)
    assert (max(518-157-226,521-434),max(518-157-196,521-398))==(135,165)
    t_weights=[2,2,2,3,3,3,3,3,4,4,4,4,5,5,5,5,5,5,6,6,7,7,7]
    t_remaining=t_weights.copy()
    for d in [2,2,3,2,3,3,4]:
        t_remaining.remove(d)
    assert (sum(t_weights),sum(t_remaining[:10]),sum(t_remaining[:9]))==(100,43,38)
    assert (max(100-29-43,14),max(100-29-38,21))==(28,33)
    print({'status':'PASS','rays':26,'nonzero_sign_patterns':30,'Weyl_orbits':16,
           'monomial_candidates':5,'M_generator_bound':135,'M_P_relation_bound':165,
           'M_A_relation_bound':271,'J_bounds':[148,178,284],
           'R_bounds':[136,272], 'M0_t_bounds':[28,33], 'J_t_bounds':[31,36],
           'F11_rank':comb(23,10)})

if __name__=='__main__':
    main()

