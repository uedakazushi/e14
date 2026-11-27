"""Independent exact checks for the faithful source-quotient construction.

The seven equations are reconstructed from full binary transvectants, without
input candidate tables.  The four-equation QQ Groebner basis is certified by
ideal membership in both directions and all Buchberger S-pairs.  A good-prime
comparison and samples of the explicit raising-operator right inverse are
additional checks.  The general proofs are in papers/sections/quotients.tex.
For the odd four-form quotient, variable covers of the certified leading
monomials give height four.  The six tau representatives are checked for
D-closedness, grading, and zero source normal form.  Their nonzero and
independent classes in N4 are proved by the two connecting maps in
odd:four-source-kernel, not by these source-polynomial checks.

Print a short summary by default; --output writes the summary and the small
explicit Groebner membership certificates to a caller-chosen JSON path.
"""
import argparse
import json
from functools import lru_cache
from itertools import combinations
from math import comb, lcm
from pathlib import Path
from time import monotonic

import sympy as sp
from sympy.polys.matrices import DomainMatrix
from sympy.polys.orderings import monomial_key

from compute_even_module import binary_power, binary_product, source_transvectant

a = sp.symbols('a0:6')
b = sp.symbols('b0:9')
variables = (*a, *b)
u, v = sp.symbols('u v')
SOURCE_NAMES = ('Q2', 'J10', 'Q3', 'G12', 'J14', 'J16', 'T22')
SOURCE_DEGREES = ((2, 0), (1, 1), (3, 0), (0, 2), (2, 1), (1, 2), (1, 3))


def transvectant(left, right, order):
    """Full derivative definition, independent of source_transvectant."""
    return sp.expand(sum(
        (-1)**i * comb(order, i)
        * sp.diff(left, u, order-i, v, i)
        * sp.diff(right, u, i, v, order-i)
        for i in range(order+1)
    ))


def primitive(expression):
    return sp.Poly(expression, *variables, domain=sp.QQ).clear_denoms()[1].primitive()[1]


@lru_cache(None)
def seven_source_equations():
    """Primitive integral equations in the order used in the paper."""
    f = sum(a[i]*u**i*v**(5-i) for i in range(6))
    g = sum(b[j]*u**j*v**(8-j) for j in range(9))
    hf, hg = transvectant(f, f, 2), transvectant(g, g, 2)
    covariants = (
        hf, transvectant(f, g, 3), transvectant(f, hf, 1),
        transvectant(g, g, 4), transvectant(f**2, g, 4),
        transvectant(f, g**2, 5), transvectant(f, g*hg, 5),
    )
    return tuple(primitive(x.subs({u: 1, v: 0})).as_expr() for x in covariants)


def raising(expression):
    return sp.expand(
        sum((i+1)*a[i+1]*sp.diff(expression, a[i]) for i in range(5))
        + sum((j+1)*b[j+1]*sp.diff(expression, b[j]) for j in range(8))
    )


def lowering(expression):
    return sp.expand(
        sum((6-i)*a[i-1]*sp.diff(expression, a[i]) for i in range(1, 6))
        + sum((9-j)*b[j-1]*sp.diff(expression, b[j]) for j in range(1, 9))
    )


def right_inverse(y, d, e):
    term, denominator, result = y, sp.Integer(1), sp.Integer(0)
    m, j = 3*d+4*e, 0
    while term:
        denominator *= (j+1)*(m+j+2)
        lowered = term
        for _ in range(j+1):
            lowered = lowering(lowered)
        result += (-1)**j*lowered/denominator
        term = raising(term)
        j += 1
    return sp.expand(result)


def check_sources(equations):
    f, g = list(reversed(a)), list(reversed(b))
    gp = sum(b[j]*u**j*v**(8-j) for j in range(9))
    hp = sp.Poly(transvectant(gp, gp, 2), u, v)
    h = [hp.coeff_monomial(u**(12-i)*v**i) for i in range(13)]
    source_formulas = (
        5*a[5]*a[3]-2*a[4]**2,
        source_transvectant(f, 5, g, 8, 3),
        25*a[5]**2*a[2]-15*a[5]*a[4]*a[3]+4*a[4]**3,
        56*b[4]*b[8]-35*b[5]*b[7]+15*b[6]**2,
        source_transvectant(binary_power(f, 2, 4), 10, g, 8, 4),
        source_transvectant(f, 5, binary_power(g, 2, 5), 16, 5),
        source_transvectant(f, 5, binary_product(g, h, 5), 20, 5),
    )
    rows = []
    for name, equation, source, (d, e) in zip(
            SOURCE_NAMES, equations, source_formulas, SOURCE_DEGREES):
        poly = sp.Poly(equation, *variables, domain=sp.QQ)
        assert poly.monic() == primitive(source).monic()
        assert raising(equation) == 0
        for monomial in poly.monoms():
            assert (sum(monomial[:6]), sum(monomial[6:])) == (d, e)
            ell = sum((i-4)*monomial[i] for i in range(6))
            ell += sum((j-6)*monomial[6+j] for j in range(9))
            assert ell == 0
        rows.append({'name': name, 'bidegree': [d, e], 'source_terms': len(poly.terms()),
                     'full_derivative_comparison': True, 'D_zero': True})
    return rows


def membership_certificates(groebner, equations):
    active = (*a[2:], *b[4:])
    ell_weights = (-2, -1, 0, 1, -2, -1, 0, 1, 2)

    @lru_cache(None)
    def monomials(d, e, ell, pos=0):
        if d < 0 or e < 0:
            return ()
        if pos == len(active):
            return ((),) if d == e == ell == 0 else ()
        maximum = d if pos < 4 else e
        return tuple((power,)+rest for power in range(maximum+1)
                     for rest in monomials(d-power if pos < 4 else d,
                                           e if pos < 4 else e-power,
                                           ell-ell_weights[pos]*power, pos+1))

    equation_dicts = [sp.Poly(f, *active, domain=sp.QQ).as_dict() for f in equations]
    certificates = []
    for poly in groebner.polys:
        target = sp.Poly(poly.as_expr(), *active, domain=sp.QQ).as_dict()
        multidegrees = {(sum(m[:4]), sum(m[4:]), sum(x*y for x, y in zip(m, ell_weights)))
                        for m in target}
        assert len(multidegrees) == 1
        d, e, ell = multidegrees.pop()
        columns, labels = [], []
        for i, ((di, ei), equation) in enumerate(zip(SOURCE_DEGREES[:4], equation_dicts)):
            for m in monomials(d-di, e-ei, ell):
                columns.append({tuple(x+y for x, y in zip(m, n)): c for n, c in equation.items()})
                labels.append((i, m))
        rows = sorted(set(target).union(*(set(column) for column in columns)))
        lookup, data = {m: i for i, m in enumerate(rows)}, {}
        for j, column in enumerate(columns+[target]):
            for m, c in column.items():
                data.setdefault(lookup[m], {})[j] = sp.QQ.convert(c)
        matrix = DomainMatrix(data, (len(rows), len(columns)+1), sp.QQ)
        reduced, pivots = matrix.rref(method='GJ')
        assert len(columns) not in pivots
        reduced_dict = reduced.to_dod()
        coefficients = [sp.Integer(0)]*4
        for row, pivot in enumerate(pivots):
            value = reduced_dict.get(row, {}).get(len(columns), sp.QQ.zero)
            if value:
                i, m = labels[pivot]
                coefficients[i] += sp.Rational(value.numerator, value.denominator) * sp.prod(
                    x**power for x, power in zip(active, m))
        assert sp.expand(sum(f*c for f, c in zip(equations, coefficients))-poly.as_expr()) == 0
        certificates.append({
            'degree': [d, e, ell], 'ambient_columns': len(columns),
            'certificate_terms': sum(len(sp.Poly(c, *active).terms()) for c in coefficients if c),
            'groebner_polynomial': str(poly.as_expr()),
            'coefficients_in_original_four': [str(sp.expand(c)) for c in coefficients],
        })
    return certificates


def verify(prime=32003):
    start = monotonic()
    assert sp.isprime(prime)
    equations = seven_source_equations()
    source_checks = check_sources(equations)
    groebner = sp.groebner(equations[:4], *variables, domain=sp.QQ, order='grevlex')
    assert len(groebner.polys) == 11
    assert all(groebner.reduce(f)[1] == 0 for f in equations[:4])
    certificates = membership_certificates(groebner, equations[:4])

    def leading(poly):
        return max(poly.terms(), key=lambda term: monomial_key('grevlex')(term[0]))

    pairs = 0
    for left, right in combinations(groebner.polys, 2):
        lm, lc = leading(left)
        rm, rc = leading(right)
        common = tuple(max(x, y) for x, y in zip(lm, rm))
        left_multiple = sp.prod(x**(n-m) for x, n, m in zip(variables, common, lm))
        right_multiple = sp.prod(x**(n-m) for x, n, m in zip(variables, common, rm))
        pair = sp.expand(left_multiple*left.as_expr()/lc-right_multiple*right.as_expr()/rc)
        assert groebner.reduce(pair)[1] == 0
        pairs += 1
    denominator = lcm(*(int(c.q) for poly in groebner.polys for c in poly.coeffs()))
    assert denominator % prime != 0
    modular = sp.groebner(equations[:4], *variables, modulus=prime, order='grevlex')

    def residue(c):
        return int(c.p)*pow(int(c.q), -1, prime) % prime

    assert [{m: residue(c) for m, c in poly.terms()} for poly in groebner.polys] == [
        {m: int(c) % prime for m, c in poly.terms()} for poly in modular.polys]

    leading_monomials = {leading(poly)[0] for poly in groebner.polys}
    required = (a[4]**2, b[6]**2, a[5]*b[5], a[3]**2*a[5]**2, a[3]**4*b[7]**2)
    assert all(sp.Poly(m, *variables).monoms()[0] in leading_monomials for m in required)
    supports = [frozenset(i for i, power in enumerate(m) if power)
                for m in leading_monomials]
    active = sorted(set().union(*supports))
    for height in range(len(active)+1):
        covers = [subset for subset in combinations(active, height)
                  if all(set(subset).intersection(support) for support in supports)]
        if covers:
            break
    assert height == 4

    denominators = [3*d+4*e for d, e in SOURCE_DEGREES[:4]]
    assert denominators == [6, 7, 9, 8]
    preimages = [sp.expand(lowering(f)/m) for f, m in zip(equations[:4], denominators)]
    assert all(raising(g) == f for f, g in zip(equations[:4], preimages))
    tau_checks = []
    for i, j in combinations(range(4), 2):
        # This is tau_ij/c in B0, with c**2 represented by b8.
        tau_source = sp.expand(equations[i]*preimages[j]-equations[j]*preimages[i])
        d, e = (sum(SOURCE_DEGREES[index][axis] for index in (i, j)) for axis in (0, 1))
        polynomial = sp.Poly(tau_source, *variables, domain=sp.QQ)
        assert raising(tau_source) == 0
        for monomial in polynomial.monoms():
            assert (sum(monomial[:6]), sum(monomial[6:])) == (d, e)
            assert sum((index-4)*monomial[index] for index in range(6)) + sum(
                (index-6)*monomial[6+index] for index in range(9)) == -1
        assert groebner.reduce(tau_source)[1] == 0
        tau_checks.append({
            'pair': [i+1, j+1], 'coefficient_bidegree': [d, e],
            'weight_including_c': 4*d+6*e+3,
            'tau_divided_by_c_source_terms': len(polynomial.terms()),
            'D_zero': True, 'source_ell': -1, 'source_normal_form_zero': True,
        })
    assert [row['weight_including_c'] for row in tau_checks] == [21, 23, 23, 25, 25, 27]
    four_kernel_checks = {
        'paper_result': 'odd:four-source-kernel',
        'required_leading_monomials': [str(m) for m in required],
        'initial_ideal_height': height,
        'minimum_variable_covers': [[str(variables[i]) for i in cover] for cover in covers],
        'preimage_denominators': denominators,
        'tau_representatives': tau_checks,
        'N4_nonzero_and_independent_checked_by_this_script': False,
        'N4_basis_proof': 'The two Koszul connecting maps in odd:four-source-kernel.',
        'source_zero_scope': 'Ideal membership in B0 only; this is not a zero, nonzero, or independence test in N4.',
    }

    samples = ((a[5], 1, 0), (b[7], 0, 1), (a[4]*b[7], 1, 1),
               (a[5]*b[6], 1, 1), (a[3]*b[8], 1, 1), (a[5]**2*b[5], 2, 1))
    for y, d, e in samples:
        lifted = right_inverse(y, d, e)
        assert raising(lifted) == y
        for m in sp.Poly(lifted, *variables).monoms():
            assert (sum(m[:6]), sum(m[6:])) == (d, e)
            assert sum((i-4)*m[i] for i in range(6))+sum((j-6)*m[6+j] for j in range(9)) == 0
    summary = {
        'status': 'PASS', 'source_checks': source_checks,
        'QQ_groebner_polynomials': len(groebner.polys),
        'QQ_groebner_terms': sum(len(poly.terms()) for poly in groebner.polys),
        'QQ_groebner_max_total_degree': max(poly.total_degree() for poly in groebner.polys),
        'groebner_denominator_lcm': denominator,
        'groebner_denominator_primes': list(sp.factorint(denominator)),
        'original_four_reduce_to_zero': 4,
        'groebner_membership_in_original_four': len(certificates),
        'membership_certificate_terms': sum(c['certificate_terms'] for c in certificates),
        'S_pairs_reduce_to_zero': pairs, 'modular_groebner_matches_QQ_reduction': prime,
        'four_source_kernel_checks': four_kernel_checks,
        'explicit_right_inverse_samples': len(samples), 'seconds': round(monotonic()-start, 3),
    }
    return summary, certificates


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--prime', type=int, default=32003)
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    summary, certificates = verify(args.prime)
    if args.output:
        args.output.write_text(json.dumps({**summary, 'groebner_membership_certificates': certificates}, indent=2)+'\n')
    print(json.dumps(summary, indent=2))
