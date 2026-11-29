"""Exact tangent-character calculation for the three ADL wall pairs.

This computes the cokernel of the embedded infinitesimal coordinate/equation
changes.  Its identification with the full Q-Gorenstein deformation space is
a separate geometric assertion, discussed in
papers/sections/hkl_transverse_models.tex.
"""
from collections import Counter
from itertools import product
from functools import reduce
from math import gcd
import sympy as sp

x0, x1, x2, x3, z = vars_ = sp.symbols("x0 x1 x2 x3 z")
ambient_degrees = (1, 1, 1, 1, 2)


def monomials(n):
    return [
        a for a in product(range(n + 1), repeat=5)
        if sum(a[i] * ambient_degrees[i] for i in range(5)) == n
    ]


def expression(a):
    return sp.prod(vars_[i] ** a[i] for i in range(5))


def calculate(name, action, branch):
    q = x0*x2 - x1**2
    f = z**2 + branch
    qweight = action[0]+action[2]
    fweight = 2*action[4]
    m2, m4 = monomials(2), monomials(4)
    rows = [(0, a) for a in m2] + [(1, a) for a in m4]
    indices = {r: i for i, r in enumerate(rows)}
    rowweights = [
        (qweight if k == 0 else fweight) - sum(a[i]*action[i] for i in range(5))
        for k, a in rows
    ]
    generators = []

    def add(label, dq, df):
        col = {}
        for k, p in [(0, dq), (1, df)]:
            for a, c in sp.Poly(p, vars_).terms():
                if c:
                    col[indices[(k, a)]] = c
        weights = {rowweights[i] for i in col}
        assert len(weights) <= 1, (name, label, weights)
        generators.append((label, col, next(iter(weights)) if weights else None))

    add("scale_q", q, 0)
    add("scale_f", 0, f)
    for a in m2:
        add("f_mod_q_" + str(a), 0, q*expression(a))
    for j in range(4):
        for i in range(4):
            add(f"x{i}d_x{j}", vars_[i]*sp.diff(q, vars_[j]), vars_[i]*sp.diff(f, vars_[j]))
    add("z_d_z", z*sp.diff(q,z), z*sp.diff(f,z))
    for a in m2:
        if a[4] == 0:
            add("quad_d_z_"+str(a), expression(a)*sp.diff(q,z), expression(a)*sp.diff(f,z))

    answer = Counter()
    for weight in sorted(set(rowweights)):
        ridx = [i for i,w in enumerate(rowweights) if w == weight]
        cols = [v for _,v,w in generators if w == weight]
        mat = sp.Matrix([[v.get(i,0) for v in cols] for i in ridx])
        dim = len(ridx) - mat.rank()
        if dim:
            answer[weight] = dim
    print(name, "raw dimensions", len(m2), len(m4), "tangent dimension", sum(answer.values()))
    print("tangent:", sorted(answer.elements()))
    print("positive:", [w for w in sorted(answer.elements()) if w>0])
    print("negative:", [w for w in sorted(answer.elements()) if w<0])
    print("zero multiplicity:", answer.get(0, 0))
    return answer


answers = {
    "E14": calculate("E14", (0,3,6,8,12), x0*x3**3+x2**4),
    "E13": calculate("E13", (0,4,8,10,15), x0*x3**3+x1*x2**2*x3),
    "E12": calculate("E12", (0,6,12,14,21), x0*x3**3+x1*x2**3),
}

# Independent computation on X0=P(1,1,2,4), with explicit quotient bases.
# The extra two abstract-X deformation directions are q+alpha*z+beta*x3^2.
a, b, c, d = small_vars = sp.symbols("a b c d")
small_degrees = (1, 1, 2, 4)


def small_monomials(degree):
    return [
        sp.prod(v**i for v, i in zip(small_vars, exponents))
        for exponents in product(range(degree + 1), repeat=4)
        if sum(i*w for i, w in zip(exponents, small_degrees)) == degree
    ]


def character(poly, torus_weights, equation_weight):
    terms = sp.Poly(poly, small_vars).terms()
    assert len(terms) == 1
    exponents = terms[0][0]
    return equation_weight - sum(i*w for i,w in zip(exponents, torus_weights))


def fixed_pair_check(name, F, torus_weights, basis, negative_subfamily):
    rows = small_monomials(8)
    rowexponents = [sp.Poly(m, small_vars).monoms()[0] for m in rows]

    def column(poly):
        coefficients = sp.Poly(poly, small_vars).as_dict()
        return sp.Matrix([coefficients.get(e, 0) for e in rowexponents])

    relations = [
        column(m*sp.diff(F, v))
        for v, deg in zip(small_vars, small_degrees)
        for m in small_monomials(deg)
    ]
    matrix = sp.Matrix.hstack(*relations)
    rank = matrix.rank()
    assert len(rows)-rank == len(basis) == 18
    assert sp.Matrix.hstack(matrix, *map(column, basis)).rank() == len(rows)
    equation_weight = 2*torus_weights[3]
    weights = [character(m, torus_weights, equation_weight) for m in basis]
    alpha = 2*torus_weights[1]-torus_weights[3]
    beta = 2*torus_weights[1]-2*torus_weights[2]
    assert Counter(weights+[alpha, beta]) == answers[name]
    positives = [m for m in basis if character(m, torus_weights, equation_weight)>0]
    chosen = positives+negative_subfamily
    assert sp.Matrix.hstack(matrix, *map(column, chosen)).rank() == rank+len(chosen)
    print(name, "fixed-X Jacobian basis verified; abstract-X weights", alpha, beta)
    print(name, "restricted subfamily weights", sorted(character(m, torus_weights, equation_weight) for m in chosen))


basis14 = ([a**(8-j)*b**j for j in range(7)]
           + [a**(6-j)*b**j*c for j in range(7)]
           + [a*b**3*c**2, b**4*c**2, b**2*c**3, c**4])
basis13 = ([a**(8-j)*b**j for j in range(9)]
           + [a**(6-j)*b**j*c for j in range(4)]+[b**6*c]
           + [a*b**3*c**2, b**4*c**2, b**2*c**3, c**4])
basis12 = ([a**(8-j)*b**j for j in range(6)]+[b**8]
           + [a**(6-j)*b**j*c for j in range(7)]
           + [a*b**3*c**2, b**4*c**2, b**2*c**3, c**4])

fixed_pair_check("E14", d**2+a**2*c**3+b**8, (0,3,8,12), basis14, [])
fixed_pair_check("E13", d**2+a**2*c**3+a*b**5*c, (0,4,10,15), basis13, [b**8])
fixed_pair_check("E12", d**2+a**2*c**3+a*b**7, (0,6,14,21), basis12, [a*b**5*c, b**8])

expected = {
    "E14": [-10,-8,-6,-6,-4,-2,-1,1,4,6,7,9,10,12,13,15,16,18,21,24],
    "E13": [-12,-10,-8,-7,-6,-4,-2,-2,2,6,8,10,12,14,16,18,20,22,26,30],
    "E12": [-16,-14,-12,-10,-9,-8,-6,-4,-2,4,10,12,16,18,22,24,28,30,36,42],
}
for name, weights in expected.items():
    assert answers[name] == Counter(weights)
    assert answers[name].get(0, 0) == 0

# Local isolated-singularity bases on a=1: the sole nonpositive coefficient
# in each local miniversal deformation has weight -2.  This is smaller than
# the negative part of the projective-pair deformation computed above.
local_bases = {
    "E14": ([b**j for j in range(7)]+[c*b**j for j in range(7)], (0,3,8,12)),
    "E13": ([b**j for j in range(9)]+[c*b**j for j in range(4)], (0,4,10,15)),
    "E12": ([b**j for j in range(6)]+[c*b**j for j in range(6)], (0,6,14,21)),
}
for name, (basis, weights) in local_bases.items():
    local_characters = [character(m, weights, 2*weights[3]) for m in basis]
    assert sorted(w for w in local_characters if w <= 0) == [-2]
    assert Counter(w for w in local_characters if w > 0) == Counter(
        w for w in answers[name].elements() if w > 0)

# Diagonal stabilizers after dividing the weighted-projective scalar and a=1.
# Character rows express D^2=C^3 and D^2=B^8 / B^5 C / B^7.
relations = {
    "E14": (sp.Matrix([[0,-3,2],[-8,0,2]]), 2, (3,8,12)),
    "E13": (sp.Matrix([[0,-3,2],[-5,-1,2]]), 1, (4,10,15)),
    "E12": (sp.Matrix([[0,-3,2],[-7,0,2]]), 1, (6,14,21)),
}
for name, (matrix, torsion, kernel) in relations.items():
    minors = [abs(int(matrix[:, cols].det())) for cols in [(0,1),(0,2),(1,2)]]
    assert reduce(gcd, minors) == torsion
    assert matrix*sp.Matrix(kernel) == sp.zeros(2,1)
    assert reduce(gcd, kernel) == 1
    print(name, "component-group order", torsion, "primitive connected weights", kernel)

n = [2,5,6,8,9,11,12,14,15,18,21]
f_weights = [14-3*i for i in range(5)]
g_weights = [21-3*j for j in range(6)]
assert sorted(f_weights+g_weights) == n
assert all((-w)%3 == 1 for w in f_weights)
assert all((-w)%3 == 0 for w in g_weights)
print("E12 residual mu_3 characters agree with curve:q-quotient.")
print("All exact checks passed (SymPy", sp.__version__+").")
