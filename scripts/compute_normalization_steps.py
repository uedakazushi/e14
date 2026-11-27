#!/usr/bin/env python3
"""Exact low-weight radical division for the finite E14 base.

Reconstructs R in each requested weight from the derivation kernel.  The
paper proves rad(PB)/P = {f in R: P*f in B}; this script computes that
space and the algebra it generates, without claiming a full normalization.
No saved kernel output or external coefficient input is required.
"""
import argparse
from collections import defaultdict
from functools import lru_cache
import json
from pathlib import Path
from time import monotonic

import sympy as sp
from sympy.polys.matrices import DomainMatrix

from compute_boundary_module import W, ZERO, mul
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


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--max-weight", type=int, default=24)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if args.max_weight < 8:
        parser.error("--max-weight must be at least 8")
    start = monotonic()
    base = FiniteBase()
    obstructions = first_step_obstructions(base)
    bounded = bounded_first_step(base, args.max_weight)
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
