#!/usr/bin/env python3
"""Exact QQ checks for the e14 nullcone lemma (2026-11-27).

Requires Python 3 and SymPy. No input files or random choices.
It constructs all octic diagonal kernels in coefficient degrees 2,...,7,
selects eight equations, certifies both chart radicals, and verifies the mixed
transvectant normal forms, the eight-element regular sequence, and the sharp
minimum weights of a ninth and a tenth element. It also checks an alternative
23-equation family without replacing the original family used by module code,
the explicit quadric component forcing an eleventh weight of at least 48,
and the explicit three-term regular form J22*J26+J24^2+K_(4,3)^2.
This is finite exact algebra, not a formal
proof of the geometric descent or associated-prime arguments.
"""

from functools import lru_cache
from math import factorial
import json
import sympy as sp


@lru_cache(None)
def monomials(i, degree, index_sum):
    if i == 9:
        return ((),) if degree == index_sum == 0 else ()
    return tuple(
        (e,) + rest
        for e in range(degree + 1)
        if index_sum >= i * e
        for rest in monomials(i + 1, degree - e, index_sum - i * e)
    )


def octic_kernels(b):
    result, dimensions = [], []
    for d in range(2, 8):
        src, dst = monomials(0, d, 6 * d), monomials(0, d, 6 * d + 1)
        lookup = {m: i for i, m in enumerate(dst)}
        matrix = sp.zeros(len(dst), len(src))
        for col, mon in enumerate(src):
            for i in range(8):
                if mon[i]:
                    target = list(mon)
                    target[i] -= 1
                    target[i + 1] += 1
                    matrix[lookup[tuple(target)], col] = mon[i] * (i + 1)
        kernel = matrix.nullspace()
        dimensions.append(len(kernel))
        for vector in kernel:
            assert matrix * vector == sp.zeros(len(dst), 1)
            result.append(sp.Add(*(
                coefficient * sp.prod(x ** e for x, e in zip(b, mon))
                for coefficient, mon in zip(vector, src) if coefficient
            )))
    assert dimensions == [1, 2, 4, 6, 11, 16]
    return result, dimensions


def remove_octic_products(b, kernels, dimensions):
    """Keep deterministic complements to products in degrees 2,...,7."""
    generators, degrees, new_counts, offset = [], [], [], 0
    chosen_indices = []
    for d, dimension in zip(range(2, 8), dimensions):
        basis = kernels[offset:offset + dimension]
        offset += dimension

        def products(i, left):
            if i == len(generators):
                return [sp.Integer(1)] if left == 0 else []
            return [generators[i]**e * product
                    for e in range(left // degrees[i] + 1)
                    for product in products(i + 1, left - e*degrees[i])]

        previous_products = products(0, d)
        mons = monomials(0, d, 6*d)

        def vector(p):
            terms = sp.Poly(p, *b, domain=sp.QQ).as_dict()
            return sp.Matrix([terms.get(mon, 0) for mon in mons])

        matrix = sp.Matrix.hstack(*[
            vector(p) for p in previous_products + basis
        ])
        pivots = matrix.rref()[1]
        assert len(pivots) == dimension
        chosen = [i - len(previous_products) for i in pivots
                  if i >= len(previous_products)]
        generators.extend(basis[i] for i in chosen)
        degrees.extend([d] * len(chosen))
        new_counts.append(len(chosen))
        chosen_indices.append(chosen)
    assert new_counts == [1, 2, 3, 4, 4, 4]
    assert chosen_indices == [[0], [0, 1], [1, 2, 3], [1, 2, 4, 5],
                              [3, 7, 8, 9], [2, 10, 11, 12]]
    assert sum(6*d for d in degrees) == 552
    return generators, degrees, new_counts


def transvectant(f, g, r, u, v):
    return sp.expand(sum(
        (-1) ** j * sp.binomial(r, j)
        * sp.diff(f, u, r - j, v, j)
        * sp.diff(g, u, j, v, r - j)
        for j in range(r + 1)
    ))


def verify_regular_five(a, b, q2, q3, g12, j10, u, v):
    """Exact identities underlying the five-element regular-sequence proof.

    Only polynomial identities, ranks, and normal forms are asserted here.
    Height five and descent to A are proved in the manuscript.
    Uses this module's sympy alias sp and transvectant().
    """
    f = sum(a[i]*u**i*v**(5-i) for i in range(6))
    g = sum(b[i]*u**i*v**(8-i) for i in range(9))
    j14 = sp.expand(transvectant(f**2, g, 4, u, v).subs({u:1, v:0}))
    expected = (
        120960*a[5]**2*b[4]-120960*a[5]*a[4]*b[5]
        +40320*(2*a[5]*a[3]+a[4]**2)*b[6]
        -35280*(2*a[5]*a[2]+2*a[4]*a[3])*b[7]
        +40320*(2*a[5]*a[1]+2*a[4]*a[2]+a[3]**2)*b[8]
    )
    assert sp.expand(j14-expected) == 0
    assert sp.expand(q2-(a[5]*a[3]-sp.Rational(2,5)*a[4]**2)) == 0
    assert sp.expand(q3-(a[5]**2*a[2]-sp.Rational(3,5)*a[5]*a[4]*a[3]
                         +sp.Rational(4,25)*a[4]**3)) == 0
    assert sp.expand(g12-(56*b[4]*b[8]-35*b[5]*b[7]+15*b[6]**2)/56) == 0
    assert sp.expand(j10-36*(10*a[5]*b[5]-12*a[4]*b[6]
                             +21*a[3]*b[7]-56*a[2]*b[8])) == 0
    equations = [q2,j10,q3,g12,j14]
    weights = [8,10,12,12,14]
    ks = [4]*6+[6]*9
    ells = [i-4 for i in range(6)]+[j-6 for j in range(9)]
    for p, weight in zip(equations, weights):
        derivative = sum((i+1)*a[i+1]*sp.diff(p,a[i]) for i in range(5))
        derivative += sum((j+1)*b[j+1]*sp.diff(p,b[j]) for j in range(8))
        assert sp.expand(derivative) == 0
        for mon in sp.Poly(p,*a,*b,domain=sp.QQ).as_dict():
            assert sum(e*k for e,k in zip(mon,ks)) == weight
            assert sum(e*ell for e,ell in zip(mon,ells)) == 0
    assert (sp.hessian(q2,(a[3],a[4],a[5]))/2).rank() == 3
    point = {a[i]:0 for i in range(6)}
    point.update({a[5]:1,a[2]:1})
    assert q2.subs(point) == 0 and q3.subs(point) == 1
    assert (sp.hessian(g12,b)/2).rank() == 5
    matrix = sp.Matrix([[sp.diff(p,x) for x in b] for p in (j10,j14)])
    assert sp.expand(matrix[:,[4,5]].det()+43545600*a[5]**3) == 0
    boundary = matrix.subs({a[5]:0,a[4]:0})
    assert sp.expand(boundary[:,[7,8]].det()-30481920*a[3]**3) == 0
    rank_one = boundary.subs(a[3],0)
    assert rank_one == sp.Matrix([[0]*8+[-2016*a[2]],[0]*9])
    assert rank_one.subs(a[2],0) == sp.zeros(2,9)
    linear_nullcone = {a[5]:0,a[4]:0,b[8]:0,b[7]:0,b[6]:0}
    assert all(sp.expand(p.subs(linear_nullcone)) == 0 for p in equations)
    return {'regular_sequence_weights':weights,
            'five_regular_sequence_source_checks':'PASS',
            'octic_quadric_rank':5,
            'linear_rank_strata_normal_forms':'PASS',
            'linear_nullcone_subspace_dimension':10}


def verify_regular_eight_and_ninth(a, b, u, v, kernels, quintic):
    """Exact source checks through the tenth form and the eleventh obstruction.

    Uses this module's sp and transvectant globals.  The geometric CM,
    associated-prime, and nullcone-descent arguments are in the manuscript.
    Source strata below refer to reduced supports, not reduced source schemes.
    """
    x = sp.Dummy('source_x')
    f = sum(a[i]*x**i for i in range(6))
    g = sum(b[i]*x**i for i in range(9))
    full_f = sum(a[i]*u**i*v**(5-i) for i in range(6))
    full_g = sum(b[i]*u**i*v**(8-i) for i in range(9))
    full_h = transvectant(full_g, full_g, 2, u, v)
    h = sp.expand(full_h.subs({u:x, v:1}))

    def source_transvectant(left, m, right, n, r):
        left, right = sp.Poly(left,x), sp.Poly(right,x)
        return sp.expand(sp.factorial(r)*sum(
            (-1)**j*sp.factorial(m-j)/sp.factorial(m-r)
            *sp.factorial(n-r+j)/sp.factorial(n-r)
            *left.nth(m-j)*right.nth(n-r+j) for j in range(r+1)))

    j16 = source_transvectant(f,5,g**2,16,5)
    j18 = source_transvectant(f**3,15,g,8,5)
    t22 = source_transvectant(f,5,g*h,20,5)
    j30 = source_transvectant(f**6,30,g,8,8)
    g12, k31 = kernels[0], kernels[2]
    l18 = k31+j18
    k54 = kernels[11]
    l30 = k54+j30
    for source,left,right,r in ((j16,full_f,full_g**2,5),
                                (j18,full_f**3,full_g,5),
                                (t22,full_f,full_g*full_h,5)):
        direct = transvectant(left,right,r,u,v).subs({u:1,v:0})
        assert sp.expand(direct-source) == 0

    for p,weight in ((j16,16),(j18,18),(k31,18),(l18,18),(t22,22),
                     (j30,30),(k54,30),(l30,30)):
        derivative = sum((i+1)*a[i+1]*sp.diff(p,a[i]) for i in range(5))
        derivative += sum((i+1)*b[i+1]*sp.diff(p,b[i]) for i in range(8))
        assert sp.expand(derivative) == 0
        for mon in sp.Poly(p,*a,*b,domain=sp.QQ).as_dict():
            assert sum(e*w for e,w in zip(mon,[4]*6+[6]*9)) == weight
            assert sum(e*w for e,w in zip(mon,[i-4 for i in range(6)]+
                                              [i-6 for i in range(9)])) == 0

    def equal(p,q):
        assert sp.cancel(p-q) == 0

    depressed = {a[4]:0,a[3]:0,a[2]:0,b[5]:0,
                 b[4]:-sp.Rational(2,3)*a[1]*b[8]/a[5]}
    rank_one = {a[5]:0,a[4]:0,a[3]:0,b[8]:0}
    rank_zero = {a[5]:0,a[4]:0,a[3]:0,a[2]:0}
    equal(g12.subs(depressed,simultaneous=True),
          sp.Rational(15,56)*(b[6]**2-sp.Rational(112,45)*a[1]*b[8]**2/a[5]))
    equal(j16.subs(depressed,simultaneous=True),
          -9600*b[8]*(6552*a[0]*b[8]-817*a[1]*b[7]-3*a[5]*b[3]))
    equal(j16.subs(rank_one),-524160*a[2]*b[7]**2)
    equal(j16.subs(rank_zero),-7862400*b[8]*(8*a[0]*b[8]-a[1]*b[7]))
    equal(sp.diff(k31,b[2]),b[8]**2)
    equal(sp.diff(j18,b[2]),0)
    equal(sp.diff(t22,b[1]),67737600*a[5]*b[8]**2)

    # I-: a5 != 0, b8=0. The seventh equation eliminates b3.
    im = {b[8]:0,b[6]:0}
    im_l = sp.factor(l18.subs(depressed,simultaneous=True).subs(im))
    equal(im_l,302400*a[5]**2*(11*a[1]*b[7]+143*a[5]*b[3]))
    im_solution = {b[3]:-a[1]*b[7]/(13*a[5])}
    equal(im_l.subs(im_solution),0)
    equal(t22.subs(depressed,simultaneous=True).subs(im).subs(im_solution),
          -sp.Rational(14238241920,13)*a[1]*b[7]**3)

    # I+: a5*b8 != 0. Eliminate a1,a0, then b2; b1 stays free.
    beta = 45*a[5]*b[6]**2/(112*b[8]**2)
    gamma = (817*beta*b[7]+3*a[5]*b[3])/(6552*b[8])
    ip = {a[1]:beta,a[0]:gamma}
    ip_l = sp.cancel(l18.subs(depressed,simultaneous=True).subs(ip,simultaneous=True))
    equal(sp.diff(ip_l,b[2]),b[8]**2)
    ip_b2 = -ip_l.subs(b[2],0)/b[8]**2
    equal(ip_l.subs(b[2],ip_b2),0)
    ip_t = sp.cancel(t22.subs(depressed,simultaneous=True)
                    .subs(ip,simultaneous=True).subs(b[2],ip_b2))
    equal(sp.diff(ip_t,b[1]),67737600*a[5]*b[8]**2)

    # II-: deg f<=1, b8=0, b7 != 0 off the nullcone; eliminate b4.
    iim = {b[8]:0,b[5]:3*b[6]**2/(7*b[7])}
    iim_l = sp.cancel(l18.subs(rank_zero).subs(iim,simultaneous=True))
    equal(iim_l,3*(49*b[4]*b[7]**2-5*b[6]**3)/1568)
    iim_solution = {b[4]:5*b[6]**3/(49*b[7]**2)}
    equal(iim_l.subs(iim_solution),0)
    equal(t22.subs(rank_zero).subs(iim,simultaneous=True).subs(iim_solution),
          -1093962240*a[1]*b[7]**3)

    # II+: deg f<=1, b8 != 0; eliminate a0,b4, then b2.
    iip = {a[0]:a[1]*b[7]/(8*b[8]),
           b[4]:(35*b[5]*b[7]-15*b[6]**2)/(56*b[8])}
    iip_l = sp.cancel(l18.subs(rank_zero).subs(iip,simultaneous=True))
    equal(sp.diff(iip_l,b[2]),b[8]**2)
    iip_b2 = -iip_l.subs(b[2],0)/b[8]**2
    equal(iip_l.subs(b[2],iip_b2),0)
    equal(t22.subs(rank_zero).subs(iip,simultaneous=True).subs(b[2],iip_b2),
          234420480*a[1]*(32*b[5]*b[8]**2-24*b[6]*b[7]*b[8]+7*b[7]**3))

    # Ninth form: add T22=0 to the four preceding reduced-support charts.
    # I- splits at a1*b7=0; II+ splits at a1*P=0.  Together with I+
    # and II-, these are the six seven-dimensional source strata.
    constant = sp.factorial(30)*sp.factorial(8)/sp.factorial(22)
    assert constant == 9515114219520000
    im_ninth = sp.cancel(l30.subs(depressed,simultaneous=True)
                         .subs(im).subs(im_solution))
    equal(im_ninth.subs(a[1],0),
          constant*a[5]**6*b[0]-sp.Rational(7,128)*b[2]*b[7]**4)
    equal(im_ninth.subs(b[7],0),constant*a[5]**6*b[0])
    ip_b1 = -ip_t.subs(b[1],0)/(67737600*a[5]*b[8]**2)
    equal(ip_t.subs(b[1],ip_b1),0)
    ip_ninth = sp.cancel(l30.subs(depressed,simultaneous=True)
                         .subs(ip,simultaneous=True)
                         .subs(b[2],ip_b2).subs(b[1],ip_b1))
    equal(sp.diff(ip_ninth,b[0]),constant*a[5]**6)
    iim_ninth = sp.cancel(l30.subs(rank_zero).subs(iim,simultaneous=True)
                          .subs(iim_solution).subs(a[1],0))
    equal(iim_ninth,-(2401*b[2]*b[7]**4-1029*b[3]*b[6]*b[7]**3
                      +12*b[6]**5)/43904)
    iip_ninth = sp.cancel(l30.subs(rank_zero).subs(iip,simultaneous=True)
                          .subs(b[2],iip_b2))
    p_split = 32*b[5]*b[8]**2-24*b[6]*b[7]*b[8]+7*b[7]**3
    equal(sp.diff(iip_ninth.subs(a[1],0),b[1]),b[8]*p_split/32)
    iip_b5 = (24*b[6]*b[7]*b[8]-7*b[7]**3)/(32*b[8]**2)
    equal(p_split.subs(b[5],iip_b5),0)
    equal(iip_ninth.subs(b[5],iip_b5),
          -9*(16*b[6]*b[8]-7*b[7]**2)**5/(1258815488*b[8]**5))

    # Source strata alone do not prove zero-divisors in A/I.  Certify
    # five independent invariant restrictions on each obstructing stratum;
    # their images are therefore components of the five-dimensional A/I.
    # C0: depressed f=a5*x^5+a1*x+a0, deg(g)<=2.
    c0 = {a[4]:0,a[3]:0,a[2]:0,**{b[i]:0 for i in range(3,9)}}
    equal(quintic[2].subs(c0),a[5]**3*a[1])
    equal(quintic[3].subs(c0),a[5]**4*a[0])
    for n in (4,5,6):
        mixed = j30 if n == 6 else source_transvectant(f**n,5*n,g,8,n+2)
        coefficient = sp.factorial(5*n)*sp.factorial(n+2)/sp.factorial(4*n-2)
        equal(mixed.subs(c0),coefficient*a[5]**n*b[6-n])

    # C1: f=0, g12=k31=0, b8!=0.  On this five-parameter family,
    # K_(5,1),K_(5,4),K_(6,9),K_(7,11),K_(7,12) are independent.
    c1 = {b[8]:1,b[7]:0,b[4]:-sp.Rational(15,56)*b[6]**2,
          b[2]:-sp.Rational(5,112)*b[5]**2-sp.Rational(15,784)*b[6]**3}
    equal(g12.subs(c1,simultaneous=True),0)
    equal(k31.subs(c1,simultaneous=True),0)
    c1_forms = [sp.expand(kernels[i].subs(c1,simultaneous=True))
                for i in (8,11,22,35,36)]
    c1_variables = [b[0],b[1],b[3],b[5],b[6]]
    c1_point = dict(zip(c1_variables,[1,2,3,4,5]))
    c1_determinant = sp.Matrix([
        [sp.diff(form,z).subs(c1_point) for z in c1_variables]
        for form in c1_forms]).det()
    assert c1_determinant == sp.Rational(90183044708727325,72313663744)

    # At f=0 every surviving monomial has weight divisible by 6.
    # On C0, eliminating the exponent r of a5 from ell=0 gives
    # k=16*s+20*t+30*u+26*v+22*w.  None of 6,12,18,24 occurs.
    # The range bounds exhaust all nonnegative exponents with k<=24.
    obstruction_weights = [6,12,18,24]
    semigroup_weights = [16,20,30,26,22]
    reachable = {0}
    for weight in semigroup_weights:
        reachable = {old+e*weight for old in reachable
                     for e in range(25//weight+1) if old+e*weight <= 24}
    assert set(obstruction_weights).isdisjoint(reachable)

    # Tenth form.  K_(6,8) is not among the original 23 parameters.
    # The alternative nullcone family is checked separately in main().
    m36 = kernels[21]+kernels[22]+quintic[2]*quintic[3]
    derivative = sum((i+1)*a[i+1]*sp.diff(m36,a[i]) for i in range(5))
    derivative += sum((i+1)*b[i+1]*sp.diff(m36,b[i]) for i in range(8))
    equal(derivative,0)
    for mon in sp.Poly(m36,*a,*b,domain=sp.QQ).as_dict():
        assert sum(e*w for e,w in zip(mon,[4]*6+[6]*9)) == 36
        assert sum(e*w for e,w in zip(mon,[i-4 for i in range(6)]+
                                              [j-6 for j in range(9)])) == 0
    j10 = source_transvectant(f,5,g,8,3)
    j14 = source_transvectant(f**2,10,g,8,4)
    nine_forms = [quintic[0],j10,quintic[1],g12,j14,j16,l18,t22,l30]
    zero_point = {z:0 for z in a+b}
    third_constant = sp.Rational(29380522500001,1269210513392640000)
    tenth_points = [
        zero_point | {a[5]:1,a[0]:1,b[7]:1,b[1]:1},
        zero_point | {a[5]:1,a[1]:1,a[0]:1},
        zero_point | {a[5]:1,a[1]:sp.Rational(45,112),b[8]:1,b[6]:1,
                      b[4]:-sp.Rational(15,56),b[2]:-sp.Rational(15,784),
                      b[0]:third_constant},
        zero_point | {a[0]:1,b[7]:1,b[3]:1,b[1]:1},
        zero_point | {b[8]:1,b[6]:1,b[5]:1,b[4]:-sp.Rational(15,56),
                      b[2]:-sp.Rational(25,392),b[1]:sp.Rational(519,38416),b[0]:1},
        zero_point | {a[1]:1,b[8]:1,b[3]:1,b[1]:1},
    ]
    expected_tenth_values = [
        -sp.Rational(35,2048),sp.Integer(1),
        sp.Rational(1469214119520001,1269210513392640000),
        -sp.Rational(35,2048),sp.Rational(135475,134456),sp.Integer(1),
    ]
    tenth_witnesses = []
    for index,(point,expected_value) in enumerate(zip(tenth_points,expected_tenth_values),1):
        assert all(sp.expand(form.subs(point)) == 0 for form in nine_forms)
        value = sp.cancel(m36.subs(point))
        assert value == expected_value and value != 0
        tenth_witnesses.append({'stratum':index,
            'nonzero_source_coordinates':{str(z):str(value) for z,value in point.items() if value},
            'M36_value':str(value)})

    # On the fifth stratum the ninth equation is an irreducible primitive
    # linear polynomial in b1.  Other ninth cuts are the unit-linear
    # equations already recorded above; the sixth has reduced support H=0.
    c1_k54 = sp.factor(k54.subs(c1,simultaneous=True))
    expected_c1_k54 = (38416*b[1]*b[5]+4116*b[3]*b[5]*b[6]
                      -231*b[5]**2*b[6]**2-288*b[6]**5)/38416
    equal(c1_k54,expected_c1_k54)
    equal(sp.diff(c1_k54,b[1]),b[5])
    assert sp.gcd(b[5],c1_k54.subs(b[1],0)) == 1

    # Images of two ninth cuts have dimension four, not merely source
    # dimension six.  This is required for the all-A minimality argument.
    c0_cut = {**c0,b[0]:0,a[5]:1}
    c0_four = [quintic[2].subs(c0_cut),quintic[3].subs(c0_cut)]
    c0_four += [source_transvectant(f**n,5*n,g,8,n+2).subs(c0_cut)
                for n in (4,5)]
    c0_four_determinant = sp.Matrix([
        [sp.diff(form,z) for z in (a[1],a[0],b[2],b[1])]
        for form in c0_four]).det()
    assert c0_four_determinant != 0
    c1_b1 = -c1_k54.subs(b[1],0)/b[5]
    equal(c1_k54.subs(b[1],c1_b1),0)
    c1_cut_variables = [b[0],b[3],b[5],b[6]]
    c1_cut_point = dict(zip(c1_cut_variables,[0,0,1,1]))
    c1_cut_forms = [sp.cancel(kernels[i].subs(c1,simultaneous=True).subs(b[1],c1_b1))
                    for i in (8,22,35,36)]
    c1_cut_determinant = sp.Matrix([
        [sp.diff(form,z).subs(c1_cut_point) for z in c1_cut_variables]
        for form in c1_cut_forms]).det()
    assert c1_cut_determinant == sp.Rational(1737787521,226775649501184)
    tenth_semigroup_weights = [16,20,22,26]
    tenth_obstruction_weights = [6,12,18,24,30]
    reachable = {0}
    for weight in tenth_semigroup_weights:
        reachable = {old+e*weight for old in reachable
                     for e in range(36//weight+1) if old+e*weight < 36}
    assert set(tenth_obstruction_weights).isdisjoint(reachable)

    # The sixth stratum after nine equations has the normalized family
    # f=a1*x, g=x^8+b3*x^3+b1*x+b0; M36 restricts to b1*b3.
    # Its b1=0 branch has invariant image C[b0,a1^2,a1*b3,b3^2].
    quadric_family = {
        a[5]:0,a[4]:0,a[3]:0,a[2]:0,a[0]:0,
        b[8]:1,b[7]:0,b[6]:0,b[5]:0,b[4]:0,b[2]:0,b[1]:0,
    }
    sixth_nine_family = quadric_family.copy()
    del sixth_nine_family[b[1]]
    equal(m36.subs(sixth_nine_family),b[1]*b[3])
    assert all(sp.expand(form.subs(quadric_family)) == 0
               for form in nine_forms+[m36])
    octic_invariant = transvectant(full_g,full_g,8,u,v)
    p24 = sp.expand(octic_invariant*b[8]**2)
    p26 = source_transvectant(f**2,10,g**3,24,8)
    full_fg3 = transvectant(full_f,full_g,3,u,v)
    p28 = source_transvectant(full_fg3.subs({u:x,v:1}),7,g**3,24,6)
    p30 = kernels[8]
    quadric_forms = [p24,p26,p28,p30]
    quadric_weights = [24,26,28,30]
    quadric_constants = [3251404800,1195656969830400,65547275673600,1]
    quadric_images = [b[0],a[1]**2,a[1]*b[3],b[3]**2]
    for form,weight,constant,image in zip(
            quadric_forms,quadric_weights,quadric_constants,quadric_images):
        derivative = sum((i+1)*a[i+1]*sp.diff(form,a[i]) for i in range(5))
        derivative += sum((i+1)*b[i+1]*sp.diff(form,b[i]) for i in range(8))
        equal(derivative,0)
        for mon in sp.Poly(form,*a,*b,domain=sp.QQ).as_dict():
            assert sum(e*w for e,w in zip(mon,[4]*6+[6]*9)) == weight
            assert sum(e*w for e,w in zip(mon,[i-4 for i in range(6)]+
                                              [j-6 for j in range(9)])) == 0
        equal(form.subs(quadric_family),constant*image)
    equal(quadric_images[2]**2,quadric_images[1]*quadric_images[3])
    quadric_jacobian = sp.Matrix([
        [sp.diff(image,z) for z in (b[0],a[1],b[3])]
        for image in (quadric_images[0],quadric_images[1],quadric_images[3])
    ]).det()
    equal(quadric_jacobian,4*a[1]*b[3])
    # ell=0 yields p=(3m+3q+6r)/2, hence m+q even and
    # k=13m+15q+24r. The image has weights 24,26,28,30.
    quadric_reachable = {0}
    for weight in quadric_weights:
        quadric_reachable = {old+e*weight for old in quadric_reachable
            for e in range(48//weight+1) if old+e*weight < 48}
    assert set([42,44,46]).isdisjoint(quadric_reachable)
    missing_monomials = {}
    for weight in (42,44,46):
        solutions = [(m,q,r,p)
            for m in range(weight//4+1)
            for q in range(weight//6+1)
            for r in range(weight//6+1)
            for p in range(weight//6+1)
            if 4*m+6*(p+q+r) == weight and 2*p == 3*m+3*q+6*r]
        assert not solutions
        missing_monomials[str(weight)] = solutions
    # The C0 beta=0 branch kills the remaining multiples of six below 42;
    # the C1 principal cut kills all weights not divisible by six.
    eleventh_c0_weights = [20,22,26]
    eleventh_c0_reachable = {0}
    for weight in eleventh_c0_weights:
        eleventh_c0_reachable = {old+e*weight for old in eleventh_c0_reachable
            for e in range(42//weight+1) if old+e*weight < 42}
    assert set(range(6,42,6)).isdisjoint(eleventh_c0_reachable)

    # Begin with six explicit weight-48 forms.  The component calculations
    # below give general regular combinations; the subsequent checks fix
    # the coefficients to obtain the three-term form recorded in the paper.
    # Component/dimension arguments and Reynolds descent are geometric.
    j22 = source_transvectant(f**4,20,g,8,6)
    j26 = source_transvectant(f**5,25,g,8,7)
    j24 = source_transvectant(f**3,15,g**2,16,7)
    for form,weight in ((j22,22),(j26,26),(j24,24)):
        derivative = sum((i+1)*a[i+1]*sp.diff(form,a[i]) for i in range(5))
        derivative += sum((i+1)*b[i+1]*sp.diff(form,b[i]) for i in range(8))
        equal(derivative,0)
        for mon in sp.Poly(form,*a,*b,domain=sp.QQ).as_dict():
            assert sum(e*w for e,w in zip(mon,[4]*6+[6]*9)) == weight
            assert sum(e*w for e,w in zip(mon,[i-4 for i in range(6)]+
                                              [j-6 for j in range(9)])) == 0
    c30 = sp.factorial(30)*sp.factorial(8)/sp.factorial(22)
    first_nine = {
        a[4]:0,a[3]:0,a[2]:0,a[1]:0,
        b[8]:0,b[6]:0,b[5]:0,b[4]:0,b[3]:0,
        b[0]:7*b[2]*b[7]**4/(128*c30*a[5]**6),
    }
    assert all(sp.cancel(form.subs(first_nine,simultaneous=True)) == 0
               for form in nine_forms)
    first_m36 = sp.factor(m36.subs(first_nine,simultaneous=True))
    equal(first_m36,-sp.Rational(35,2048)*b[1]*b[7]**5)
    first_j24 = sp.factor(j24.subs(first_nine,simultaneous=True))
    equal(first_j24,326918592000*a[5]**2*b[7]*(a[5]*b[2]-a[0]*b[7]))
    # On the b7=0 branch this is C0 with beta=0.  On C0 the two
    # components of M36=0 are beta=0 and gamma=0; J22*J26 and Q4^3
    # respectively are nonzero.  No numerical point substitutes for this
    # factorization/component argument.
    c0_tenth_m36 = sp.factor(m36.subs(c0_cut))
    equal(c0_tenth_m36,a[1]*a[0])
    c22 = sp.factorial(20)*sp.factorial(6)/sp.factorial(14)
    c26 = sp.factorial(25)*sp.factorial(7)/sp.factorial(18)
    equal(j22.subs(c0_cut),c22*b[2])
    equal(j26.subs(c0_cut),c26*b[1])
    equal(quintic[2].subs(c0_cut),a[1])

    # Third stratum: normalize b8=1.  Its free coordinates are
    # alpha=a5!=0, t=b7, z=b6, r=b3.  Q4 is a unit times z^2.
    # To prove that no component of M36 is contained in z=0, it is enough
    # to exhibit a nonzero coefficient of M36 restricted to z=0.
    ip_b0 = -ip_ninth.subs(b[0],0)/(c30*a[5]**6)
    third_specialize = {b[8]:1,b[6]:0}
    third_zero_z = {
        a[4]:0,a[3]:0,a[2]:0,a[1]:0,a[0]:a[5]*b[3]/2184,
        b[8]:1,b[6]:0,b[5]:0,b[4]:0,
        b[2]:sp.cancel(ip_b2.subs(third_specialize,simultaneous=True)),
        b[1]:sp.cancel(ip_b1.subs(third_specialize,simultaneous=True)),
        b[0]:sp.cancel(ip_b0.subs(third_specialize,simultaneous=True)),
    }
    assert all(sp.cancel(form.subs(third_zero_z,simultaneous=True)) == 0
               for form in nine_forms)
    third_m36_zero_z = sp.cancel(m36.subs(third_zero_z,simultaneous=True))
    third_r2_coefficient = sp.factor(sp.Poly(third_m36_zero_z,b[3]).nth(2))
    equal(third_r2_coefficient,
          b[7]*(sp.Rational(5621472000,91)*a[5]**3-sp.Rational(5147,5824)*b[7]))
    assert third_r2_coefficient != 0
    third_q4 = sp.cancel(quintic[2].subs(depressed,simultaneous=True)
                         .subs(ip,simultaneous=True).subs(b[8],1))
    equal(third_q4,sp.Rational(45,112)*a[5]**4*b[6]**2)

    # Fourth stratum, after b7=1 and b6=0: M36 has the single component
    # b1=0, and K_(4,3)=-b3/512 is nonzero on it.
    fourth_nine = {
        a[5]:0,a[4]:0,a[3]:0,a[2]:0,a[1]:0,
        b[8]:0,b[7]:1,b[6]:0,b[5]:0,b[4]:0,b[2]:0,
    }
    assert all(sp.cancel(form.subs(fourth_nine,simultaneous=True)) == 0
               for form in nine_forms)
    equal(m36.subs(fourth_nine,simultaneous=True),-sp.Rational(35,2048)*b[1])
    equal(kernels[6].subs(fourth_nine,simultaneous=True),-b[3]/512)

    # Fifth stratum C1: three degree-four octic forms have common zero
    # locus of dimension at most two already in its ambient five-space.
    # If b6=0 the equations are b0=0 and b3*b5=0; if b6!=0 then
    # 7*b5^2+4*b6^3=0, b3=2*b6^4/(49*b5), b0=-b6^4/87808.
    # Thus no three-dimensional component of K54=M36=0 is contained in
    # their common zero locus.  The dimension inference is geometric.
    c1_quartics = [sp.factor(kernels[i].subs(c1,simultaneous=True))
                   for i in (4,5,6)]
    c1_quartic_expected = [
        b[3]*b[5]-b[5]**2*b[6]/7-6*b[6]**4/49,
        -sp.Rational(15,784)*b[6]*(7*b[5]**2+4*b[6]**3),
        b[0]+b[5]**2*b[6]/1568+33*b[6]**4/87808,
    ]
    for actual,expected in zip(c1_quartics,c1_quartic_expected):
        equal(actual,expected)
    assert [sp.factor(form.subs(b[6],0)) for form in c1_quartics] == [
        b[3]*b[5],0,b[0]]
    c1_nonzero_z = {b[3]:2*b[6]**4/(49*b[5]),b[0]:-b[6]**4/87808}
    c1_curve = sp.Poly(7*b[5]**2+4*b[6]**3,b[5],b[6],domain=sp.QQ)
    for form in c1_quartics:
        numerator = sp.cancel(form.subs(c1_nonzero_z,simultaneous=True)).as_numer_denom()[0]
        assert sp.Poly(numerator,b[5],b[6],domain=sp.QQ).rem(c1_curve).is_zero
    # Sixth stratum: both components b1=0 and b3=0 allow b0 freely.
    equal(kernels[6].subs(sixth_nine_family),b[0])

    # Fix the coefficients: F48 = J22*J26 + J24^2 + K_(4,3)^2.
    # The fixed sum, rather than merely one of its summands, must be
    # nonzero on every component.  Four strata simplify immediately.
    equal(j26.subs(first_nine,simultaneous=True),c26*a[5]**5*b[1])
    equal(kernels[6].subs(first_nine,simultaneous=True),0)
    c0_nine = {**c0,b[0]:0}
    equal(j24.subs(c0_nine),0)
    equal(kernels[6].subs(c0_nine),0)
    equal(j22.subs(c0_nine)*j26.subs(c0_nine),c22*c26*a[5]**9*b[1]*b[2])
    for chart in (fourth_nine,sixth_nine_family):
        assert all(sp.cancel(form.subs(chart,simultaneous=True)) == 0
                   for form in (j22,j26,j24))

    # C1: (K54,K43) is prime since K54 is primitive linear in b1,
    # independent of b0, and K43 is monic linear in b0.  A point of this
    # prime locus with M36!=0 proves that its intersection with M36 has
    # dimension two, excluding every three-dimensional component.
    c1_fixed_point = {**{z:0 for z in a},b[8]:1,b[7]:0,b[6]:1,b[5]:1,
        b[4]:-sp.Rational(15,56),b[3]:0,b[2]:-sp.Rational(25,392),
        b[1]:sp.Rational(519,38416),b[0]:-sp.Rational(89,87808)}
    assert all(sp.expand(form.subs(c1_fixed_point)) == 0
               for form in (g12,k31,k54,kernels[6]))
    c1_fixed_witness = sp.cancel(m36.subs(c1_fixed_point))
    equal(c1_fixed_witness,sp.Rational(28247,4302592))

    # Third stratum: work over QQ[a5^+/-1,b7,b6,b3].  The numerator of
    # M36 is primitive in a5, as certified by its leading coefficient
    # and the two nondivisibility checks below.  A specialization which
    # preserves its a5-degree then detects every possible common factor.
    third_normal = {
        a[4]:0,a[3]:0,a[2]:0,
        a[1]:beta.subs(b[8],1),a[0]:gamma.subs(b[8],1),
        b[8]:1,b[5]:0,b[4]:-sp.Rational(15,56)*b[6]**2,
        b[2]:sp.cancel(ip_b2.subs(b[8],1)),
        b[1]:sp.cancel(ip_b1.subs(b[8],1)),
        b[0]:sp.cancel(ip_b0.subs(b[8],1)),
    }
    equal(ip_ninth.subs(b[0],ip_b0),0)
    third_fixed_forms = [sp.cancel(form.subs(third_normal,simultaneous=True))
                         for form in (m36,j22,j26,j24,kernels[6])]
    third_m36,third_j22,third_j26,third_j24,third_k43 = third_fixed_forms
    third_f48 = sp.cancel(third_j22*third_j26+third_j24**2+third_k43**2)
    third_m_num,third_m_den = third_m36.as_numer_denom()
    third_f_num,third_f_den = third_f48.as_numer_denom()
    third_m_poly = sp.Poly(third_m_num,a[5])
    assert third_m_poly.degree() == 15
    third_m_leading = sp.factor(third_m_poly.LC())
    equal(third_m_leading,
          767298810662092800000*b[6]**2*(112*b[3]+12255*b[6]**2*b[7]))
    equal(third_m36.subs(b[6],0),third_m36_zero_z)
    # The nonzero r^2 coefficient already checked excludes b6.
    # Setting b7=b3=0,b6=1 lies on the other leading-coefficient factor.
    third_leading_factor_witness = sp.factor(
        third_m_num.subs({b[7]:0,b[6]:1,b[3]:0}))
    equal(third_leading_factor_witness,
          368050176*(1469214119520000*a[5]**6+1))
    assert third_leading_factor_witness != 0

    theta = sp.Symbol('T')
    third_coprime_point = {b[7]:0,b[6]:1,b[3]:1}
    def primitive_T(poly):
        alpha_poly = sp.Poly(poly.subs(third_coprime_point),a[5],domain=sp.QQ)
        content,alpha_poly = alpha_poly.primitive()
        assert content.q == 1 and int(content) % 11 != 0
        terms = []
        for (degree,),coefficient in alpha_poly.terms():
            assert degree % 3 == 0
            terms.append(coefficient*theta**(degree//3))
        return sp.Poly(sp.Add(*terms),theta,domain=sp.QQ)
    third_m_special = primitive_T(third_m_num)
    third_f_special = primitive_T(third_f_num)
    assert third_m_special.degree()*3 == third_m_poly.degree()
    assert third_m_special.degree() == 5 and third_f_special.degree() == 8
    equal(third_m_special.as_expr(),
          233493888600000*theta**5-840050788439052288000000*theta**3
          -370294566556320000*theta**2+1)
    special_den = 1269210513392640000
    assert special_den % 11 == 6
    special_chart_coefficients = [sp.cancel(third_normal[b[i]].subs(third_coprime_point))
                                  for i in (2,1,0)]
    special_chart_expected = [
        -15*(29381560320*a[5]**3+13)/10192,
        -sp.Rational(2239,7644),
        (29380522500000*a[5]**6+1)/(special_den*a[5]**6),
    ]
    for actual,expected in zip(special_chart_coefficients,special_chart_expected):
        equal(actual,expected)
    special_form_restrictions = [sp.cancel(form.subs(third_coprime_point))
                                 for form in (third_j22,third_j26,third_j24,third_k43)]
    special_form_expected = [
        -sp.Rational(58320000,637)*a[5]**4*(9490243983360*a[5]**3+3107),
        -sp.Rational(46495652400000,13)*a[5]**5,
        230861664000*a[5]**3,
        (506375180640000*a[5]**6+1)/(special_den*a[5]**6),
    ]
    for actual,expected in zip(special_form_restrictions,special_form_expected):
        equal(actual,expected)
    equal(third_m36.subs(third_coprime_point),
          third_m_special.as_expr().subs(theta,a[5]**3)/(special_den*a[5]**6))
    special_product_scale = sp.Rational(58320000*46495652400000,637*13)
    assert (special_den**2*special_product_scale).is_Integer
    equal(third_f_special.as_expr(),
          special_den**2*special_product_scale*theta**7*(9490243983360*theta+3107)
          +special_den**2*230861664000**2*theta**6
          +(506375180640000*theta**2+1)**2)
    # All rational denominators are scalar multiples of powers of a5.
    # Their scalar parts and the primitive-content factors are units mod 11.
    third_denominator_units = []
    for denominator,alpha_degree in ((third_m_den,6),(third_f_den,12)):
        scalar = sp.cancel(denominator/a[5]**alpha_degree)
        assert scalar.is_Integer and int(scalar)%11 != 0
        third_denominator_units.append(int(scalar)%11)
    m11 = sp.Poly(third_m_special,theta,modulus=11)
    f11 = sp.Poly(third_f_special,theta,modulus=11)
    assert m11.degree() == 5 and f11.degree() == 8
    assert m11 == sp.Poly(-5*theta**5+theta**3-theta**2+1,theta,modulus=11)
    assert f11 == sp.Poly(-2*theta**8-4*theta**7+theta**4+2*theta**2+1,
                         theta,modulus=11)
    bezout_m = -5*theta**7+2*theta**6-5*theta**5+4*theta**4-4*theta**3+theta**2-2*theta-5
    bezout_f = -4*theta**4+3*theta**3+4*theta**2+2*theta-5
    assert sp.Poly(bezout_m*m11.as_expr()+bezout_f*f11.as_expr()-1,
                   theta,modulus=11).is_zero

    eleventh_certificate = {
        'eleventh_quadric_source_family':'f=a1*x; g=x^8+b3*x^3+b0',
        'eleventh_sixth_nine_M36_restriction':'b1*b3',
        'eleventh_quadric_ten_equations_vanish':'PASS',
        'eleventh_quadric_forms':[
            '(g,g)_8*g(w)^2','(f^2,g^3)_8(w)',
            '((f,g)_3,g^3)_6(w)','K_(5,1)'],
        'eleventh_quadric_form_weights':quadric_weights,
        'eleventh_quadric_evaluation_constants':quadric_constants,
        'eleventh_quadric_normalized_images':[str(z) for z in quadric_images],
        'eleventh_quadric_D_and_gradings':'PASS',
        'eleventh_quadric_ring':'QQ[U,V,W,Z]/(W^2-V*Z)',
        'eleventh_quadric_image_jacobian':str(quadric_jacobian),
        'eleventh_quadric_missing_source_monomials':missing_monomials,
        'eleventh_C0_branch_semigroup_weights':eleventh_c0_weights,
        'eleventh_C0_branch_missing_weights':list(range(6,42,6)),
        'eleventh_necessary_weight_lower_bound':48,
        'eleventh_existence_at_bound_proved':True,
        'eleventh_obstruction_scope':
            'all A_k with 0<k<48 after the fixed ten forms; geometric proof in manuscript',
        'eleventh_weight48_candidates':[
            'Q4^3','J22*J26','((f^3,g^2)_7(w))^2',
            'K_(4,1)^2','K_(4,2)^2','K_(4,3)^2'],
        'eleventh_weight48_mixed_D_and_gradings':'PASS',
        'eleventh_weight48_first_M36':str(first_m36),
        'eleventh_weight48_first_J24':str(first_j24),
        'eleventh_weight48_C0_M36':str(c0_tenth_m36),
        'eleventh_weight48_third_Q4':str(third_q4),
        'eleventh_weight48_third_M36_at_z0_r2_coefficient':str(third_r2_coefficient),
        'eleventh_weight48_fourth_M36':'-35*b1/2048',
        'eleventh_weight48_fourth_K43':'-b3/512',
        'eleventh_weight48_C1_quartics':[str(form) for form in c1_quartics],
        'eleventh_weight48_C1_common_zero_dimension_upper_bound':2,
        'eleventh_weight48_sixth_K43':'b0',
        'eleventh_weight48_existence_scope':
            'fixed F48=J22*J26+J24^2+K_(4,3)^2; every component of all six source strata, CM, and Reynolds descent in manuscript',
        'eleventh_weight48_fixed_form':'J22*J26+J24^2+K_(4,3)^2',
        'eleventh_weight48_fixed_coefficients':[0,1,1,0,0,1],
        'eleventh_weight48_fixed_easy_strata':'PASS: fixed sums on every component, not just individual summands',
        'eleventh_weight48_fixed_C1_prime_locus_witness':str(c1_fixed_witness),
        'eleventh_weight48_fixed_third_primitive_numerator':{
            'alpha_degree':15,'leading_coefficient':str(third_m_leading),
            'leading_linear_factor_nondivisibility':str(third_leading_factor_witness),
            'z_nondivisibility':'nonzero z=0,r^2 coefficient checked above'},
        'eleventh_weight48_fixed_third_denominators':[str(third_m_den),str(third_f_den)],
        'eleventh_weight48_fixed_third_specialized_numerators':[
            str(third_m_special.as_expr()),str(third_f_special.as_expr())],
        'eleventh_weight48_fixed_third_mod11':{
            'specialization':{'b7':0,'b6':1,'b3':1},
            'T':'a5^3','degrees':[5,8],
            'specialized_denominator':special_den,
            'specialized_b2_b1_b0':[str(form) for form in special_chart_coefficients],
            'specialized_J22_J26_J24_K43':[str(form) for form in special_form_restrictions],
            'denominator_scalar_units':third_denominator_units,
            'M':str(m11.as_expr()),'F':str(f11.as_expr()),
            'bezout_M':str(bezout_m),'bezout_F':str(bezout_f),
            'bezout_result':1},
    }

    return {'eight_regular_sequence_source_D_and_gradings':'PASS',
            'eight_regular_sequence_direct_transvectants':'PASS',
            'sixth_source_normal_forms':'PASS',
            'seventh_four_linear_eliminations':'PASS',
            'eighth_four_component_nonvanishings':'PASS',
            'ninth_fixed_form':'(f^6,g)_8 + K_(5,4)',
            'ninth_regular_form_weight':30,
            'ninth_source_D_and_gradings':'PASS',
            'ninth_six_component_nonvanishings':'PASS',
            'ninth_C0_five_independent_restrictions':'PASS',
            'ninth_C1_jacobian_forms':[(5,1),(5,4),(6,9),(7,11),(7,12)],
            'ninth_C1_jacobian_variables':[str(z) for z in c1_variables],
            'ninth_C1_jacobian_point':[1,2,3,4,5],
            'ninth_C1_jacobian_determinant':str(c1_determinant),
            'ninth_C0_semigroup_weights':semigroup_weights,
            'ninth_C0_missing_weights':obstruction_weights,
            'ninth_minimum_homogeneous_weight':30,
            'ninth_minimality_scope':'all A_k with 0<k<30; geometric proof in manuscript',
            'tenth_fixed_form':'K_(6,8)+K_(6,9)+Q4*Q5',
            'tenth_regular_form_weight':36,
            'tenth_source_D_and_gradings':'PASS',
            'tenth_six_component_nonvanishing_witnesses':tenth_witnesses,
            'tenth_C1_primitive_linear_equation':str(c1_k54),
            'tenth_C0_four_independent_restrictions':'PASS',
            'tenth_C1_cut_jacobian_forms':[(5,1),(6,9),(7,11),(7,12)],
            'tenth_C1_cut_jacobian_variables':[str(z) for z in c1_cut_variables],
            'tenth_C1_cut_jacobian_point':[0,0,1,1],
            'tenth_C1_cut_jacobian_determinant':str(c1_cut_determinant),
            'tenth_C0_semigroup_weights':tenth_semigroup_weights,
            'tenth_C0_missing_weights':tenth_obstruction_weights,
            'tenth_minimum_homogeneous_weight':36,
            'tenth_minimality_scope':'all A_k with 0<k<36 after the fixed nine forms; geometric proof in manuscript',
            **eleventh_certificate}


def main():
    b = sp.symbols('b0:9')
    a = sp.symbols('a0:6')
    u, v, A, B, C, q = sp.symbols('u v A B C q')
    kernels, dimensions = octic_kernels(b)
    octic_generators, octic_degrees, new_counts = remove_octic_products(b, kernels, dimensions)
    full_octic_generators = octic_generators
    selected_indices = [0, 2, 5, 6, 8, 13, 16, 17]
    selected_kernel_labels = [(2, 0), (3, 1), (4, 3), (5, 1),
                              (5, 4), (6, 9), (7, 11), (7, 12)]
    octic_generators = [full_octic_generators[i] for i in selected_indices]
    octic_degrees = [octic_degrees[i] for i in selected_indices]
    assert octic_degrees == [2, 3, 4, 5, 5, 6, 7, 7]
    assert sum(6*d for d in octic_degrees) == 234
    first = sp.groebner(
        [p.subs({b[8]: 1, b[7]: 0}) for p in octic_generators], *b[:7],
        order='lex', domain=sp.QQ
    )
    expected = [
        87808*b[0] + b[6]**4,
        52706752*b[1]**2 + 9*b[6]**7,
        134456*b[1]*b[3] - 3*b[6]**6,
        9604*b[1]*b[5] + 3*b[6]**5,
        b[6]**3*(5488*b[1] - 3*b[5]*b[6]**2),
        784*b[2] - 5*b[6]**3,
        343*b[3]**2 + b[6]**5,
        49*b[3]*b[5] - 2*b[6]**4,
        b[6]**3*(14*b[3] + b[5]*b[6]),
        56*b[4] + 15*b[6]**2,
        7*b[5]**2 + 4*b[6]**3,
    ]
    # Exact power-membership certificates. They imply that every common
    # zero of the selected equations satisfies all reference equations.
    # No radical computation or probabilistic rank test is assumed.
    first_chart_powers = [3, 2, 2, 2, 2, 4, 2, 3, 2, 1, 4]
    for polynomial, exponent in zip(expected, first_chart_powers):
        assert first.reduce(sp.expand(polynomial**exponent))[1] == 0
    assert len(first.polys) == 15
    parameterization = dict(zip(b[:7], [
        -7*q**8, 48*q**7, -140*q**6, 224*q**5, -210*q**4,
        112*q**3, -28*q**2
    ]))
    assert all(sp.expand(p.subs(parameterization)) == 0 for p in expected)
    second = sp.groebner(
        [p.subs({b[8]: 0, b[7]: 1, b[6]: 0}) for p in octic_generators], *b[:6],
        order='lex', domain=sp.QQ
    )
    assert [p.as_expr() for p in second.polys] == list(b[:6])
    third = kernels[0].subs({b[8]: 0, b[7]: 0})
    assert sp.Poly(third, b[6]).degree() == 2 and third != 0
    assert sp.expand(kernels[0] - (56*b[4]*b[8]-35*b[5]*b[7]+15*b[6]**2)/56) == 0

    # An alternative 23-equation presentation replaces K_(6,9) by
    # K_(6,8)+K_(6,9).  Preserve the ORIGINAL family and its outputs above:
    # the two ideals need only have the same radical, not be equal.
    alternative_octic_generators = octic_generators.copy()
    assert sp.expand(alternative_octic_generators[5]-kernels[22]) == 0
    alternative_octic_generators[5] += kernels[21]
    alternative_first = sp.groebner(
        [p.subs({b[8]:1,b[7]:0}) for p in alternative_octic_generators],
        *b[:7],order='lex',domain=sp.QQ)
    alternative_first_chart_powers = [3,2,2,3,2,4,3,3,2,1,4]
    for polynomial,exponent in zip(expected,alternative_first_chart_powers):
        assert alternative_first.reduce(sp.expand(polynomial**exponent))[1] == 0
    assert len(alternative_first.polys) == 18
    alternative_second = sp.groebner(
        [p.subs({b[8]:0,b[7]:1,b[6]:0}) for p in alternative_octic_generators],
        *b[:6],order='lex',domain=sp.QQ)
    assert [p.as_expr() for p in alternative_second.polys] == list(b[:6])
    alternative_parameterization = {b[8]:1,b[7]:0,**parameterization}
    assert all(sp.expand(p.subs(alternative_parameterization)) == 0
               for p in alternative_octic_generators)

    # Every smaller-weight even invariant vanishes at f=0, g=x^8+x:
    # a surviving diagonal monomial has 2*e8=5*e1, hence degree >=7.
    weight42_point = {x: 0 for x in b}
    weight42_point.update({b[1]: 1, b[8]: 1})
    offset7 = sum(dimensions[:-1])
    assert all(p.subs(weight42_point) == 0 for p in kernels[:offset7])
    assert kernels[offset7+11].subs(weight42_point) == 1

    # Four quintic equations a5^(r-1) * coefficient_(5-r)(f(x-p)).
    p = a[4] / (5*a[5])
    quintic = []
    for r in range(2, 6):
        equation = sp.cancel(a[5]**(r-1) * sum(
            sp.binomial(i, 5-r)*a[i]*(-p)**(i-5+r) for i in range(5-r, 6)
        ))
        equation = sp.Poly(equation, *a, domain=sp.QQ).as_expr()
        assert sp.expand(sum((i+1)*a[i+1]*sp.diff(equation, a[i]) for i in range(5))) == 0
        quintic.append(equation)
    assert quintic[0].subs(a[5], 0) == -sp.Rational(2, 5)*a[4]**2

    source = lambda p: sp.expand(p.subs({u: 1, v: 0}))
    g = sum(b[i]*u**i*v**(8-i) for i in range(9))
    full_f = sum(a[i]*u**i*v**(5-i) for i in range(6))
    global_q2 = transvectant(full_f, full_f, 2, u, v)/80
    assert sp.expand(source(global_q2)-quintic[0]) == 0
    assert sp.expand(global_q2.subs({u:0,v:1})-(a[0]*a[2]-sp.Rational(2,5)*a[1]**2)) == 0
    quadric_matrix = sp.hessian(quintic[0], (a[3],a[4],a[5]))/2
    assert quadric_matrix.det() != 0  # rank 3, hence geometrically irreducible
    global_f10 = transvectant(full_f, g, 3, u, v)
    f10_source = 36*(10*a[5]*b[5]-12*a[4]*b[6]+21*a[3]*b[7]-56*a[2]*b[8])
    assert sp.expand(source(global_f10)-f10_source) == 0
    regular_pair_point = {x:0 for x in list(a)+list(b)}
    regular_pair_point.update({a[5]:1,b[5]:1})
    assert quintic[0].subs(regular_pair_point) == 0
    assert f10_source.subs(regular_pair_point) == 360
    for n in range(1, 7):
        obtained = source(transvectant(A**n*u**(5*n), g, n+2, u, v))
        constant = factorial(5*n)//factorial(4*n-2)*factorial(n+2)
        assert obtained == constant*A**n*b[6-n]

    f = sum(a[i]*u**i*v**(5-i) for i in range(4))
    pure = B*u**8
    tests = [
        (f, pure**2, 5, a[0]*B**2),
        (f**2, pure**3, 8, (a[1]**2+2*a[0]*a[2])*B**3),
        (f, pure, 3, a[2]*B),
        (f**2, pure, 4, a[3]**2*B),
    ]
    for left, right, r, target in tests:
        ratio = sp.cancel(source(transvectant(left, right, r, u, v))/target)
        assert ratio.is_Rational and ratio != 0

    special = B*u**8 + C*u**7*v
    hessian = transvectant(special, special, 2, u, v)
    assert hessian == -98*C**2*u**12
    tests = [
        (f, hessian**2, 5, {}, a[0]*C**4),
        (f, special*hessian, 5, {a[0]: 0}, a[1]*C**3),
        (f, hessian, 3, {}, a[2]*C**2),
        (f, special, 3, {a[2]: 0}, a[3]*C),
    ]
    for left, right, r, substitution, target in tests:
        value = source(transvectant(left, right, r, u, v)).subs(substitution)
        ratio = sp.cancel(value/target)
        assert ratio.is_Rational and ratio != 0
    # Each of the mixed n=1,...,6 equations is necessary among this family.
    # For n0, take w=(1,0), f=u^5, g=u^(6-n0)v^(n0+2).
    # This point is outside the nullcone but kills all other 22 equations.
    # The finite-sevenfold-root octic case alone would miss these points.
    for n0 in range(1, 7):
        degree = 6-n0
        counter_f, counter_g = u**5, u**degree*v**(8-degree)
        counter_h = transvectant(counter_g, counter_g, 2, u, v)
        counter_mixed = [source(transvectant(counter_f**n, counter_g, n+2, u, v))
                         for n in range(1, 7)]
        assert [i+1 for i,x in enumerate(counter_mixed) if x] == [n0]
        for left,right,order in [(counter_f,counter_g**2,5),
                                 (counter_f**2,counter_g**3,8),
                                 (counter_f,counter_h**2,5),
                                 (counter_f,counter_g*counter_h,5),
                                 (counter_f,counter_h,3)]:
            assert source(transvectant(left,right,order,u,v)) == 0
        counter_a = {a[i]: int(i == 5) for i in range(6)}
        counter_b = {b[i]: int(i == degree) for i in range(9)}
        assert all(e.subs(counter_a) == 0 for e in quintic)
        assert all(e.subs(counter_b) == 0 for e in octic_generators)
    weights = ([8, 12, 16, 20] + [6*d for d in octic_degrees]
               + [4*n+6 for n in range(1, 7)] + [16, 26, 28, 22, 16])
    assert len(weights) == 23 and sum(weights) == 518
    codimension = len(weights) - 13
    last_shift_bound = sum(weights) - 156
    sorted_weights = sorted(weights)
    regular_five = verify_regular_five(
        a, b, quintic[0], quintic[1], kernels[0], f10_source, u, v)
    regular_extensions = verify_regular_eight_and_ninth(a, b, u, v, kernels, quintic)
    regular_weights = [8, 10, 12, 12, 14, 16, 18, 22]
    # The manuscript proves regularity off the nullcone and then descends to A.
    # Quotienting the polynomial resolution preserves all minimal shifts.
    remaining_weights = sorted_weights.copy()
    for weight in regular_weights:
        remaining_weights.remove(weight)
    assert len(remaining_weights) == 15 and sum(remaining_weights) == 406
    assert sum(remaining_weights)-156+sum(regular_weights) == last_shift_bound
    sigma_c = sum(remaining_weights[:codimension])
    sigma_c_minus_one = sum(remaining_weights[:codimension-1])
    module_bound = last_shift_bound - sigma_c
    linear_relation_bound = last_shift_bound - sigma_c_minus_one
    assert codimension == 10 and last_shift_bound == 362
    assert sigma_c == 226 and sigma_c_minus_one == 196
    assert min(weights) == 8 and module_bound == 136 and linear_relation_bound == 166
    # The sharp ninth form has weight 30.  Removing it changes the quotient
    # dimension and a-invariant, but not either bound from the weighted lemma.
    ninth_remaining_weights = remaining_weights.copy()
    ninth_remaining_weights.remove(regular_extensions['ninth_regular_form_weight'])
    ninth_a_invariant = -156+sum(regular_weights)+30
    ninth_sigma_c = sum(ninth_remaining_weights[:codimension])
    ninth_sigma_c_minus_one = sum(ninth_remaining_weights[:codimension-1])
    ninth_last_shift = sum(ninth_remaining_weights)+ninth_a_invariant
    ninth_module_bound = ninth_last_shift-ninth_sigma_c
    ninth_linear_relation_bound = ninth_last_shift-ninth_sigma_c_minus_one
    assert len(ninth_remaining_weights) == 14 and sum(ninth_remaining_weights) == 376
    assert ninth_a_invariant == -14 and ninth_last_shift == last_shift_bound
    assert (ninth_sigma_c,ninth_sigma_c_minus_one) == (sigma_c,sigma_c_minus_one)
    assert (ninth_module_bound,ninth_linear_relation_bound) == (136,166)
    # Use the alternative 23 parameters, then replace their weight-36
    # parameter by M36 via the graded triangular change Y36 -> Y36+Q4*Q5.
    tenth_remaining_weights = ninth_remaining_weights.copy()
    tenth_remaining_weights.remove(regular_extensions['tenth_regular_form_weight'])
    tenth_a_invariant = ninth_a_invariant+36
    tenth_sigma_c = sum(tenth_remaining_weights[:codimension])
    tenth_sigma_c_minus_one = sum(tenth_remaining_weights[:codimension-1])
    tenth_last_shift = sum(tenth_remaining_weights)+tenth_a_invariant
    assert len(tenth_remaining_weights) == 13 and sum(tenth_remaining_weights) == 340
    assert tenth_a_invariant == 22 and tenth_last_shift == 362
    assert (tenth_sigma_c,tenth_sigma_c_minus_one) == (226,196)
    assert (tenth_last_shift-tenth_sigma_c,tenth_last_shift-tenth_sigma_c_minus_one) == (136,166)
    print(json.dumps({
        'status': 'PASS', 'coefficient_field': 'QQ',
        'octic_kernel_dimensions_d2_to_d7': dimensions,
        'octic_new_counts_d2_to_d7': new_counts,
        'octic_selected_kernel_labels': selected_kernel_labels,
        'octic_selected_original_indices': selected_indices,
        'octic_equation_count': len(octic_generators),
        'octic_equation_weight_sum': sum(6*d for d in octic_degrees),
        'first_chart_radical_certificate_powers': first_chart_powers,
        'first_chart_groebner_basis_size': len(first.polys),
        'second_chart_ideal': '(b0,b1,b2,b3,b4,b5)',
        'alternative_octic_replacement': 'K_(6,9) -> K_(6,8)+K_(6,9)',
        'alternative_first_chart_radical_certificate_powers': alternative_first_chart_powers,
        'alternative_first_chart_groebner_basis_size': len(alternative_first.polys),
        'alternative_second_chart_ideal': '(b0,b1,b2,b3,b4,b5)',
        'alternative_comparison_scope': 'same nullcone radical; equality of parameter ideals not asserted',
        'module_computation_parameter_family': 'original 23 equations, unchanged',
        'mixed_transvectant_normal_forms': 'PASS',
        'weight42_necessary_even_generator': 'K_(7,11)(x^8+x)=1',
        'mixed_n1_to_n6_omission_counterexamples': 'PASS',
        'nullcone_equation_max_automorphic_weight': 42,
        'nullcone_equation_max_standard_degree': 35,
        'nullcone_equation_count': len(weights),
        'nullcone_equation_weight_sum': sum(weights),
        'resolution_codimension': codimension,
        'resolution_last_shift_bound': last_shift_bound,
        'nullcone_sorted_weights': sorted_weights,
        **regular_five,
        **regular_extensions,
        'initial_regular_sequence_weights': regular_five['regular_sequence_weights'],
        'regular_sequence_weights': regular_weights,
        'quotient_polynomial_weights': remaining_weights,
        'quotient_polynomial_weight_sum': sum(remaining_weights),
        'quotient_a_invariant': -44,
        'koszul_sigma_c': sigma_c,
        'koszul_sigma_c_minus_one': sigma_c_minus_one,
        'even_ring_generation_bound': module_bound,
        'even_ring_module_relation_bound': linear_relation_bound,
        'even_ring_algebra_relation_bound': 2*module_bound,
        'ninth_regular_sequence_weights': regular_weights+[30],
        'ninth_quotient_polynomial_weights': ninth_remaining_weights,
        'ninth_quotient_polynomial_weight_sum': sum(ninth_remaining_weights),
        'ninth_quotient_a_invariant': ninth_a_invariant,
        'ninth_koszul_sigma_c': ninth_sigma_c,
        'ninth_koszul_sigma_c_minus_one': ninth_sigma_c_minus_one,
        'ninth_even_ring_generation_bound': ninth_module_bound,
        'ninth_even_ring_module_relation_bound': ninth_linear_relation_bound,
        'ninth_even_ring_algebra_relation_bound': 2*ninth_module_bound,
        'ninth_bound_improvement': False,
        'tenth_regular_sequence_weights': regular_weights+[30,36],
        'tenth_parameter_family': 'alternative 23 equations',
        'tenth_quotient_polynomial_weights': tenth_remaining_weights,
        'tenth_quotient_polynomial_weight_sum': sum(tenth_remaining_weights),
        'tenth_quotient_a_invariant': tenth_a_invariant,
        'tenth_koszul_sigma_c': tenth_sigma_c,
        'tenth_koszul_sigma_c_minus_one': tenth_sigma_c_minus_one,
        'tenth_even_ring_generation_bound': 136,
        'tenth_even_ring_module_relation_bound': 166,
        'tenth_even_ring_algebra_relation_bound': 272,
        'tenth_bound_improvement': False,
    }, indent=2))


if __name__ == '__main__':
    main()
