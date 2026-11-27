#!/usr/bin/env python3
"""Exact low-weight radical division for the finite E14 base.

Reconstructs R in each requested weight from the derivation kernel.  The
paper proves rad(PB)/P = {f in R: P*f in B}; this script computes that
space and the algebra it generates, without claiming a full normalization.
No saved kernel output or external coefficient input is required.

With --second-step, use M=(Bred:P) through weight maximum+9 to compute
the second radical-division algebra exactly through maximum<=24.  The
weight14 gap gives B1_N=M_N plus two/three-factor M products for N<=47;
P*f in B1 is therefore tested by P^2*f in Bred+P*(those products).
The resulting identity and every first-module P certificate are exported.
"""
import argparse
from collections import defaultdict
from functools import lru_cache
import json
from pathlib import Path
from time import monotonic

import sympy as sp
from sympy.polys.matrices import DomainMatrix

from compute_boundary_module import W, ZERO, as_t, mul
from compute_even_module import KernelCoordinates, nullcone_equations
from compute_finite_base_relations import (
    reduced_forms, reverse_sparse_rank, source_candidates,
)


def combination(polynomials, coefficients):
    result = defaultdict(lambda: sp.QQ.zero)
    for polynomial, coefficient in zip(polynomials, coefficients):
        if coefficient:
            for monomial, value in polynomial.items():
                result[monomial] += coefficient * value
    return {m: c for m, c in result.items() if c}


def rref_columns(columns):
    keys = sorted({m for p in columns for m in p})
    position = {m: i for i, m in enumerate(keys)}
    entries = defaultdict(dict)
    for j, polynomial in enumerate(columns):
        for monomial, coefficient in polynomial.items():
            entries[position[monomial]][j] = sp.QQ(coefficient)
    matrix = DomainMatrix(dict(entries), (len(keys), len(columns)), sp.QQ)
    reduced, pivots = matrix.rref(method="GJ")
    return reduced.to_dod(), pivots, matrix.shape


class FiniteBase:
    def __init__(self):
        self.forms = sorted(
            [f for f in reduced_forms(source_candidates(nullcone_equations()))
             if f["name"] != "p57"],
            key=lambda f: (f["weight"], f["name"]),
        )
        self.a_positions = [W.index(16 - 3*i) for i in range(6)]
        self.degrees = [self.degree(f["poly"]) for f in self.forms]
        self.P = next(f["poly"] for f in self.forms if f["name"] == "p14")
        assert len(self.forms) == 42 and self.degree(self.P) == 5

    def degree(self, polynomial):
        values = {sum(m[i] for i in self.a_positions) for m in polynomial}
        assert len(values) == 1
        return values.pop()

    @lru_cache(None)
    def monomials(self, weight, degree, first=0):
        if weight == 0:
            return ((),) if degree == 0 else ()
        if weight < 0 or degree < 0:
            return ()
        return tuple(
            (i,) + tail for i in range(first, len(self.forms))
            if self.forms[i]["weight"] <= weight and self.degrees[i] <= degree
            for tail in self.monomials(weight-self.forms[i]["weight"],
                                       degree-self.degrees[i], i)
        )

    @lru_cache(None)
    def value(self, monomial):
        if not monomial:
            return {ZERO: sp.QQ.one}
        return mul(self.forms[monomial[0]]["poly"], self.value(monomial[1:]))

    def certificate(self, terms):
        return [[str(c), [self.forms[i]["name"] for i in m]] for c, m in terms]


def named_low_forms():
    """Fixed source formulas restricted faithfully to c=1, b7=0."""
    a, b = sp.symbols("a0:6"), sp.symbols("b0:7")
    by_weight = {16-3*i: a[i] for i in range(6)}
    by_weight.update({24-3*j: b[j] for j in range(7)})
    variables = [by_weight[w] for w in W]
    H = 28*a[1]+3*a[3]*b[6]-2*a[4]*b[5]+2*a[5]*b[4]
    U = (40*a[5]**2*b[4]-40*a[4]*a[5]*b[5]+12*a[4]**2*b[6]
         +30*a[3]*a[5]*b[6]+56*a[2]*a[4])
    I = 3*a[3]**2-8*a[2]*a[4]+20*a[1]*a[5]
    expressions = {"U14": U, "V14": a[5]*H, "F15": a[5]*I}
    return {name: {m: sp.QQ.convert(c) for m, c in
                   sp.Poly(f, *variables, domain=sp.QQ).terms()}
            for name, f in expressions.items()}


def membership_check(base, target, weight, degree, name):
    products = base.monomials(weight, degree)
    columns = [base.value(m) for m in products]
    rows, pivots, shape = rref_columns(columns+[target])
    member = len(columns) not in pivots
    rank = len(pivots) - (not member)
    assert reverse_sparse_rank(columns) == rank
    assert reverse_sparse_rank(columns+[target]) == len(pivots)
    result = {"target": name, "weight": weight, "quintic_degree": degree,
              "matrix_shape_with_target": shape, "base_columns": len(columns),
              "base_rank": rank, "rank_with_target": len(pivots),
              "belongs": member, "reverse_QQ_rank_verified": True}
    if member:
        terms = [(rows.get(i, {}).get(len(columns), sp.QQ.zero), products[j])
                 for i, j in enumerate(pivots)]
        terms = [(c, m) for c, m in terms if c]
        assert combination([base.value(m) for c, m in terms],
                           [c for c, m in terms]) == target
        result["certificate"] = base.certificate(terms)
    return result


def first_step_obstructions(base):
    named = named_low_forms()
    U, V, F = [named[n] for n in ["U14", "V14", "F15"]]
    targets = [("P*U14^2", mul(base.P, mul(U, U)), 51, 9),
               ("P*U14*V14", mul(base.P, mul(U, V)), 51, 9),
               ("P*V14^2", mul(base.P, mul(V, V)), 51, 9),
               ("P*F15", mul(base.P, F), 38, 8),
               ("P^2*F15", mul(base.P, mul(base.P, F)), 61, 13)]
    result = [membership_check(base, p, w, d, name) for name, p, w, d in targets]
    assert [r["belongs"] for r in result] == [False, False, False, False, True]
    return result


def serialize_form(form):
    return {k: form[k] for k in ["name", "weight", "degree", "certificate"]} | {
        "source_terms": [[str(c), list(m)] for m, c in sorted(form["source"].items())]
    }


def bounded_first_step(base, maximum):
    rows, generators, module_basis = [], [], []
    for weight in range(8, maximum+1):
        kernel = KernelCoordinates(weight)
        module_weight, blocks = [], []
        for degree, block in sorted(kernel.blocks.items()):
            polynomials, sources = [], []
            for j in range(len(block["free"])):
                source, polynomial = kernel.generator(degree, j)
                polynomials.append(polynomial)
                sources.append({tuple(m): sp.QQ(c) for c, m in source})
            products = base.monomials(weight+23, degree+5)
            columns = [base.value(m) for m in products]
            multiplied = [mul(base.P, f) for f in polynomials]
            reduced, pivots, _ = rref_columns(columns+multiplied)
            pivot_set = set(pivots)
            base_rank = sum(j < len(columns) for j in pivots)
            target_pivots = [j for j in pivots if j >= len(columns)]
            assert reverse_sparse_rank(columns) == base_rank
            assert reverse_sparse_rank(columns+multiplied) == len(pivots)
            count = 0
            for j in range(len(polynomials)):
                target_column = len(columns)+j
                if target_column in pivot_set:
                    continue
                coefficients = [sp.QQ.zero]*len(polynomials)
                coefficients[j] = sp.QQ.one
                certificate = []
                for i, pivot in enumerate(pivots):
                    coefficient = reduced.get(i, {}).get(target_column, sp.QQ.zero)
                    if not coefficient:
                        continue
                    if pivot >= len(columns):
                        coefficients[pivot-len(columns)] -= coefficient
                    else:
                        certificate.append((coefficient, products[pivot]))
                polynomial = combination(polynomials, coefficients)
                source = combination(sources, coefficients)
                assert mul(base.P, polynomial) == combination(
                    [base.value(m) for c, m in certificate],
                    [c for c, m in certificate])
                module_weight.append({"name": f"DIV{weight}_{len(module_weight)+1}",
                    "weight": weight, "degree": degree, "poly": polynomial,
                    "source": source, "certificate": base.certificate(certificate)})
                count += 1
            assert count == len(polynomials)-len(target_pivots)
            blocks.append({"quintic_degree": degree, "R_dimension": len(polynomials),
                           "B_numerator_rank": base_rank,
                           "B_numerator_columns": len(columns),
                           "division_dimension": count})

        @lru_cache(None)
        def products_of_generators(k, first=0):
            if k == 0:
                return ((),)
            return tuple((i,)+tail for i in range(first, len(generators))
                         if generators[i]["weight"] <= k
                         for tail in products_of_generators(k-generators[i]["weight"], i))

        @lru_cache(None)
        def product_value(m):
            if not m:
                return {ZERO: sp.QQ.one}
            return mul(generators[m[0]]["poly"], product_value(m[1:]))

        old = [product_value(m) for m in products_of_generators(weight)]
        all_columns = old+[f["poly"] for f in module_weight]
        _, pivots, _ = rref_columns(all_columns)
        assert reverse_sparse_rank(all_columns) == len(pivots)
        assert reverse_sparse_rank(old) == sum(j < len(old) for j in pivots)
        selected = [module_weight[j-len(old)] for j in pivots if j >= len(old)]
        generators.extend(selected)
        module_basis.extend(module_weight)
        rows.append({"weight": weight, "R_dimension": kernel.dimension,
                     "division_module_dimension": len(module_weight),
                     "first_ring_dimension": len(pivots),
                     "algebra_indecomposables": len(selected), "blocks": blocks})
    return {"rows": rows, "first_ring_generators": list(map(serialize_form, generators)),
            "division_module_bases": list(map(serialize_form, module_basis)),
            "reverse_QQ_rank_verified": True,
            "source_reconstruction_and_P_certificates_verified": True}


def normalization_source_forms():
    """Fixed full-source forms used by second division and the weight16 audit."""
    from itertools import combinations
    from verify_plucker import construct_source, construct_extra_columns
    from verify_nullcone import transvectant

    a, b, c, qs, vs, deriv = construct_source()
    H = (28*a[1]*c**2-7*a[2]*b[7]+3*a[3]*b[6]
         -2*a[4]*b[5]+2*a[5]*b[4])
    extra_q, extra_v, _ = construct_extra_columns(a, b, c)
    qs = qs+[560*c*H]+extra_q
    vs = vs+[-140*b[7]*H]+extra_v
    minors = {(i+1, j+1): sp.expand(qs[i]*vs[j]-qs[j]*vs[i])
              for i, j in combinations(range(7), 2)}
    q1, q2, q3, q4, q5, q6, q7 = qs
    P = minors[1, 4]
    I = 3*a[3]**2-8*a[2]*a[4]+20*a[1]*a[5]
    E = (10*a[5]**2*b[4]-10*a[4]*a[5]*b[5]+4*a[4]**2*b[6]
         +5*a[3]*a[5]*b[6]-7*a[3]*a[4]*b[7]+7*a[3]**2*c**2)
    X = (-112*a[4]*b[4]*c**2+70*a[4]*b[5]*b[7]-30*a[4]*b[6]**2
         +350*a[5]*b[3]*c**2-105*a[5]*b[4]*b[7]+25*a[5]*b[5]*b[6])
    Y = (112*a[2]*b[6]*c**2-49*a[2]*b[7]**2-84*a[3]*b[5]*c**2
         +21*a[3]*b[6]*b[7]+42*a[4]*b[5]*b[7]-24*a[4]*b[6]**2
         +140*a[5]*b[3]*c**2-70*a[5]*b[4]*b[7]+20*a[5]*b[5]*b[6])
    F17 = -c*(56*a[1]*a[4]*c**2-35*a[1]*a[5]*b[7]-14*a[2]*a[4]*b[7]
              +20*a[2]*a[5]*b[6]+6*a[3]*a[4]*b[6]-15*a[3]*a[5]*b[5]
              -4*a[4]**2*b[5]+20*a[4]*a[5]*b[4]-25*a[5]**2*b[3])
    u, v = sp.symbols("u v")
    f = sum(a[i]*u**i*v**(5-i) for i in range(6))
    g = sum(b[i]*u**i*v**(8-i) for i in range(8))+c**2*u**8
    source = lambda expression: sp.expand(expression.subs({u: 1, v: 0}))
    M16 = source(transvectant(f, g**2, 5, u, v))
    FH = source(transvectant(f, transvectant(g, g, 2, u, v), 3, u, v))
    forms = {"X16": X, "Y16": Y, "F17_2": F17, "G17": F17-q6/4,
             "F15": c*a[5]*I, "E14": E, "V14": a[5]*H,
             "U14": 3*E+5*a[5]*H-7*c**2*I,
             "P": P, "n": 2*q1**3-q4**2, "q1": q1, "q6": q6,
             "L39": 2*q1**2*minors[1, 3]+q4*minors[3, 4],
             "M16": M16, "FH": FH}
    checks = {
        "X16_transvectant": X-source(transvectant(f, transvectant(g, g, 4, u, v), 1, u, v))/5760,
        "G17_transvectant": forms["G17"]-c*source(transvectant(f, transvectant(f, g, 4, u, v), 1, u, v))/3600,
        "P_X16": P*X+forms["L39"]/4,
        "FH_weight16": FH-8640*X+15840*Y,
        "P_G17": P*forms["G17"]-forms["n"]*X/260+forms["n"]*M16/299520
                  -(-2*q1**2*minors[1, 5]+q4*minors[4, 5])/560
                  -sp.Rational(11, 16)*q6*P,
        "P2_G17": P**2*forms["G17"]+forms["n"]*forms["L39"]/1040
                   +forms["n"]*P*M16/299520
                   -P*(-2*q1**2*minors[1, 5]+q4*minors[4, 5])/560
                   -sp.Rational(11, 16)*q6*P**2,
    }
    assert all(sp.expand(r) == 0 for r in checks.values())
    variables = a+b+(c,)
    weights = [4]*6+[6]*8+[3]
    ell = [i-4 for i in range(6)]+[j-6 for j in range(8)]+[1]
    for name, weight in [("X16", 16), ("Y16", 16), ("G17", 17), ("F15", 15)]:
        assert deriv(forms[name]) == 0
        assert {(sum(e*w for e, w in zip(m, weights)), sum(e*l for e, l in zip(m, ell)))
                for m in sp.Poly(forms[name], *variables).monoms()} == {(weight, 0)}
    return variables, forms, {"full_source_identities": list(checks),
                              "D_and_gradings_verified": True}


def bounded_second_step(base, maximum, first):
    """Exact B^[2] through weight<=24, from M through maximum+9.

    The proof of the weight14/15 cutoffs is in the paper.  The full first
    module, not its algebra generators alone, is used in all products.
    """
    assert 15 <= maximum <= 24
    first_rows = {r["weight"]: r for r in first["rows"]}
    assert max(first_rows) >= maximum+9
    assert all(first_rows[w]["first_ring_dimension"] == first_rows[w]["R_dimension"]
               for w in range(8, 15))
    module = []
    name_to_index = {f["name"]: i for i, f in enumerate(base.forms)}
    for form in first["division_module_bases"]:
        if not 14 <= form["weight"] <= maximum+9:
            continue
        polynomial = as_t([(sp.QQ(c), m) for c, m in form["source_terms"]])
        terms = [(sp.QQ(c), tuple(name_to_index[n] for n in word))
                 for c, word in form["certificate"]]
        assert mul(base.P, polynomial) == combination(
            [base.value(m) for c, m in terms], [c for c, m in terms])
        module.append(dict(form, poly=polynomial))
    module.sort(key=lambda f: (f["weight"], f["degree"], f["name"]))

    @lru_cache(None)
    def products(weight, degree, count, first_index=0):
        if count == 0:
            return ((),) if weight == degree == 0 else ()
        if weight < 14*count or degree < 0:
            return ()
        return tuple((i,)+tail for i in range(first_index, len(module))
                     if module[i]["weight"] <= weight-14*(count-1)
                     and module[i]["degree"] <= degree
                     for tail in products(weight-module[i]["weight"],
                                          degree-module[i]["degree"], count-1, i))

    @lru_cache(None)
    def product_value(indices):
        if not indices:
            return {ZERO: sp.QQ.one}
        return mul(module[indices[0]]["poly"], product_value(indices[1:]))

    rows, blocks, bases = [], [], []
    squared = mul(base.P, base.P)
    for weight in range(8, maximum+1):
        kernel = KernelCoordinates(weight)
        weight_dimension = 0
        for degree, block in sorted(kernel.blocks.items()):
            sources, polynomials = [], []
            for j in range(len(block["free"])):
                source, polynomial = kernel.generator(degree, j)
                sources.append({tuple(m): sp.QQ(c) for c, m in source})
                polynomials.append(polynomial)
            if not polynomials:
                continue
            base_monomials = base.monomials(weight+46, degree+10)
            base_columns = [base.value(m) for m in base_monomials]
            module_products = products(weight+23, degree+5, 2)+products(weight+23, degree+5, 3)
            product_columns = [mul(base.P, product_value(m)) for m in module_products]
            columns = base_columns+product_columns
            targets = [mul(squared, f) for f in polynomials]
            reduced, pivots, shape = rref_columns(columns+targets)
            count = len(polynomials)-sum(p >= len(columns) for p in pivots)
            weight_dimension += count
            for j in range(len(polynomials)):
                target = len(columns)+j
                if target in pivots:
                    continue
                coefficients = [sp.QQ.zero]*len(polynomials)
                coefficients[j] = sp.QQ.one
                base_terms, product_terms = [], []
                for i, pivot in enumerate(pivots):
                    coefficient = reduced.get(i, {}).get(target, sp.QQ.zero)
                    if not coefficient:
                        continue
                    if pivot >= len(columns):
                        coefficients[pivot-len(columns)] -= coefficient
                    elif pivot < len(base_columns):
                        base_terms.append((coefficient, base_monomials[pivot]))
                    else:
                        product_terms.append((coefficient, module_products[pivot-len(base_columns)]))
                polynomial = combination(polynomials, coefficients)
                source = combination(sources, coefficients)
                b = combination([base.value(m) for c, m in base_terms], [c for c, m in base_terms])
                q = combination([product_value(m) for c, m in product_terms], [c for c, m in product_terms])
                assert mul(squared, polynomial) == combination([b, mul(base.P, q)], [1, 1])
                bases.append({"name": f"SEC{weight}_{1+sum(f['weight'] == weight for f in bases)}",
                    "weight": weight, "degree": degree,
                    "source_terms": [[str(c), list(m)] for m, c in sorted(source.items())],
                    "P_squared_certificate": {
                        "Bred_terms": base.certificate(base_terms),
                        "P_times_products": [[str(c), [module[i]["name"] for i in m]]
                                             for c, m in product_terms]},
                    "first_high_module_definition": "P*f-q; its P multiple is the displayed Bred expression."})
            blocks.append({"weight": weight, "quintic_degree": degree,
                           "R_dimension": len(polynomials), "second_step_dimension": count,
                           "Bred_columns": len(base_columns),
                           "first_module_product_columns": len(product_columns),
                           "base_and_product_rank": sum(p < len(columns) for p in pivots),
                           "matrix_shape": shape})
        assert weight_dimension >= first_rows[weight]["first_ring_dimension"]
        rows.append({"weight": weight, "R_dimension": kernel.dimension,
                     "first_step_dimension": first_rows[weight]["first_ring_dimension"],
                     "second_step_dimension": weight_dimension})
        base.value.cache_clear()
        product_value.cache_clear()
    return {"rows": rows, "blocks": blocks, "second_step_bases": bases,
            "first_module_factor_names": [f["name"] for f in module],
            "first_module_maximum_weight": maximum+9,
            "source_reconstruction_and_P_squared_certificates_verified": True,
            "scope": "Exact second radical-division algebra through the stated weight; no all-weight generation claim."}


def verify_second_step_named_forms(first, second):
    """Short full-source identities and B2=B1[F15,G17] only in computed weights."""
    variables, forms, checks = normalization_source_forms()
    full = {name: {m: sp.QQ.convert(c) for m, c in sp.Poly(f, *variables).terms()}
            for name, f in forms.items()}
    decode = lambda f: {tuple(m): sp.QQ(c) for c, m in f["source_terms"]}
    comparisons = []
    for row in second["rows"]:
        weight = row["weight"]
        old = [decode(f) for f in first["division_module_bases"] if f["weight"] == weight]
        current = [decode(f) for f in second["second_step_bases"] if f["weight"] == weight]
        extra = ([full["F15"]] if weight == 15 else [full["G17"]] if weight == 17
                 else [mul(full["q1"], full["F15"])] if weight == 23 else [])
        _, pivots, _ = rref_columns(old+extra)
        _, augmented, _ = rref_columns(old+extra+current)
        assert len(pivots) == len(augmented) == row["second_step_dimension"]
        comparisons.append({"weight": weight, "B1_F15_G17_dimension": len(pivots)})
    old17 = [decode(f) for f in first["division_module_bases"] if f["weight"] == 17]
    assert len(rref_columns(old17+[full["G17"]])[1]) == 2
    current16 = [decode(f) for f in second["second_step_bases"] if f["weight"] == 16]
    assert len(current16) == 4 and len(rref_columns(current16+[full["Y16"]])[1]) == 5
    checks.update({"bounded_B2_equals_B1_F15_G17": comparisons,
                   "G17_minimum_P_denominator_exponent": 2,
                   "Y16_outside_second_step": True,
                   "global_P_conductor_exponent_lower_bound": 3})
    return checks, full


def weight16_module_fibre(base, x, y):
    """C15[X,Y]/(C15_+), in weights 16m and quintic degrees m, m<=3.

    The caller supplies C15=Bred[U14,V14,F15] as a FiniteBase (with forms
    sorted and degrees reset before any cached product enumeration), and the
    native-QQ T polynomials X16,Y16.  Uses the existing module imports
    mul, ZERO, sp, rref_columns and reverse_sparse_rank.
    """
    assert base.degree(x) == base.degree(y) == 1
    powers_x, powers_y = [{ZERO: sp.QQ.one}, x], [{ZERO: sp.QQ.one}, y]
    for _ in range(2, 4):
        powers_x.append(mul(powers_x[-1], x))
        powers_y.append(mul(powers_y[-1], y))
    rows = []
    for m in range(1, 4):
        columns = []
        for k in range(m):
            mons = base.monomials(16*(m-k), m-k)
            coefficients = [base.value(mon) for mon in mons]
            for i in range(k+1):
                monomial = mul(powers_x[i], powers_y[k-i])
                columns.extend(mul(p, monomial) for p in coefficients)
        lower = len(columns)
        columns.extend(mul(powers_x[i], powers_y[m-i]) for i in range(m+1))
        _, pivots, shape = rref_columns(columns)
        lower_rank = sum(j < lower for j in pivots)
        assert reverse_sparse_rank(columns[:lower]) == lower_rank
        assert reverse_sparse_rank(columns) == len(pivots)
        assert len(pivots)-lower_rank == m+1
        rows.append({'degree': m, 'weight': 16*m, 'quintic_degree': m,
                     'lower_columns': lower, 'matrix_shape': shape,
                     'lower_rank': lower_rank, 'rank': len(pivots),
                     'module_fibre_dimension': m+1})
    assert [(r['lower_rank'], r['rank']) for r in rows] == [(1, 3), (12, 15), (74, 78)]
    return {
        'base': 'C15=Bred[U14,V14,F15]',
        'module_fibre_rows': rows,
        'independent_reverse_QQ_ranks_verified': True,
        'minimal_module_generators_lower_bound': 10,
        'uniform_monic_degree_lower_bound_for_R16_minus_C15_16': 4,
        'complete_module_presentation_computed': False,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--max-weight", type=int, default=24)
    parser.add_argument("--second-step", action="store_true",
                        help="Compute the exact second step through max-weight<=24, using the first module through max-weight+9.")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if args.max_weight < 8:
        parser.error("--max-weight must be at least 8")
    if args.second_step and not 15 <= args.max_weight <= 24:
        parser.error("--second-step requires 15 <= --max-weight <= 24")
    start = monotonic()
    base = FiniteBase()
    obstructions = first_step_obstructions(base)
    bounded = bounded_first_step(base, args.max_weight+9 if args.second_step else args.max_weight)
    if args.second_step:
        second = bounded_second_step(base, args.max_weight, bounded)
        source_checks, source_forms = verify_second_step_named_forms(bounded, second)
        c15 = FiniteBase.__new__(FiniteBase)
        c15.a_positions = list(base.a_positions)
        c15.forms = list(base.forms)+[
            {"name": name, "weight": weight,
             "poly": as_t([(c, list(m)) for m, c in source_forms[name].items()])}
            for name, weight in [("U14", 14), ("V14", 14), ("F15", 15)]]
        c15.forms.sort(key=lambda f: (f["weight"], f["name"]))
        c15.degrees = [c15.degree(f["poly"]) for f in c15.forms]
        c15.P = base.P
        weight16_checks = weight16_module_fibre(
            c15, as_t([(c, list(m)) for m, c in source_forms["X16"].items()]),
            as_t([(c, list(m)) for m, c in source_forms["Y16"].items()]))
        result = {"status": "PASS", "field": "QQ", "maximum_weight": args.max_weight,
                  "scope": "Exact second radical-division algebra, bounded in weight; the first module is reconstructed nine weights further.",
                  "obstructions": obstructions, "bounded_first_step": bounded,
                  "bounded_second_step": second, "short_source_checks": source_checks,
                  "weight16_module_checks": weight16_checks,
                  "seconds": monotonic()-start}
        if args.output:
            args.output.write_text(json.dumps(result, indent=2)+"\n")
        print(json.dumps({k: v for k, v in result.items()
                          if k not in {"bounded_first_step", "bounded_second_step"}}
                         | {"rows": second["rows"]}, indent=2))
        return
    result = {"status": "PASS", "field": "QQ", "maximum_weight": args.max_weight,
              "scope": "First radical-division algebra only, bounded in weight. "
                       "The radical-contraction theorem and finite termination are proved in the paper.",
              "obstructions": obstructions, "bounded_first_step": bounded,
              "seconds": monotonic()-start}
    if args.output:
        args.output.write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps({k: v for k, v in result.items() if k != "bounded_first_step"}
                     | {"rows": bounded["rows"]}, indent=2))


if __name__ == "__main__":
    main()
