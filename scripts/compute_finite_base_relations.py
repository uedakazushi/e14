#!/usr/bin/env python3
"""Exact finite bases, minimal generators, and quadratic coefficients for E14.

The original finite base is S3[the 23 nullcone forms].  The reduced finite
base deletes F2G3, FH, K_7_11 and replaces K_5_1,K_5_4 by their sum.
Four nullcone forms already belong to S3.  In either base the additional
identity p57=175616*q5*K_4_3 eliminates one of the 28 Pluecker coordinates.

This program determines the minimal generators of these *defined subrings*,
not of R.  Its exact QQ ranks enumerate every product at the weights of the
finite input set.  The independent rank audit reverses both columns and pivot
order.  Quadratic coordinates use the proved faithful T slice and the existing
reconstruction of Frac(R)/Frac(S3).  The output may be regenerated; it should
not be committed to the repository.

For the reduced base, 70 Pluecker polynomials, 13 linear equations and one
quadratic equation are exported in the 42 minimal variables.  The theorem
identifies the full kernel with their saturation by q1*q5*P*n.  This program
does not compute the saturation Groebner basis or the normalization.  Output
polynomials retain factored powers; all numerators are checked by exact
inverse substitution, and all weights and field identities are verified.

Examples:
  python scripts/compute_finite_base_relations.py --minimal-only
  python scripts/compute_finite_base_relations.py --minimal-only --integrality14 4 \
      --output /tmp/integrality14.json
  python scripts/compute_finite_base_relations.py --minimal-only --integrality14 5 \
      --module14 5 --output /tmp/weight14-extensions.json
  python scripts/compute_finite_base_relations.py --output /tmp/finite-base.json \
      --summary /tmp/finite-base-summary.json
"""
import argparse
from collections import defaultdict
from datetime import date
from functools import lru_cache
from itertools import combinations
import json
from pathlib import Path
from time import monotonic

import sympy as sp
from sympy.polys.matrices import DomainMatrix
from sympy.polys.rings import ring

from compute_boundary_module import W, ZERO, mul
from compute_even_module import nullcone_equations
import compute_quadratic_coordinates as quadratic
from verify_plucker import construct_source, construct_extra_columns
from verify_nullcone import octic_kernels

DUPLICATES = {'Q2', 'Q3', 'K_2_0', 'M1'}
REMOVED = {'F2G3', 'FH', 'K_7_11', 'K_5_1', 'K_5_4'}
Q_WEIGHTS = [8, 10, 12, 12, 13, 17, 21]


def reduced_forms(forms):
    """The smaller finite base; equality with the original base is not claimed."""
    reduced = [f for f in forms if f['name'] not in REMOVED]
    first = next(f for f in forms if f['name'] == 'K_5_1')
    second = next(f for f in forms if f['name'] == 'K_5_4')
    polynomial = dict(first['poly'])
    for m, c in second['poly'].items():
        polynomial[m] = polynomial.get(m, 0) + c
    reduced.append({'name': 'K30_hat', 'weight': 30,
                    'kind': 'nullcone',
                    'poly': {m: c for m, c in polynomial.items() if c}})
    return reduced


def source_candidates(nullcone):
    """All 28 minors and the 19 nonduplicate nullcone forms, in faithful T."""
    a, b, c, qs, vs, deriv = construct_source()
    H = (28*a[1]*c**2 - 7*a[2]*b[7] + 3*a[3]*b[6]
         - 2*a[4]*b[5] + 2*a[5]*b[4])
    extra_q, extra_v, (_, _, _, s24) = construct_extra_columns(a, b, c)
    qs = qs + [560*c*H] + extra_q
    vs = vs + [-140*b[7]*H] + extra_v
    expressions = [('q'+str(i+1), Q_WEIGHTS[i], qs[i]) for i in range(7)]
    expressions += [
        ('p'+str(i+1)+str(j+1), Q_WEIGHTS[i]+Q_WEIGHTS[j]+3,
         qs[i]*vs[j]-qs[j]*vs[i]) for i, j in combinations(range(7), 2)]
    source = a+b[:7]
    positions = ([W.index(16-3*i) for i in range(6)]
                 + [W.index(24-3*j) for j in range(7)])
    result = []
    for name, weight, expression in expressions:
        assert deriv(sp.expand(expression)) == 0, name
        polynomial = {}
        for m, coefficient in sp.Poly(
                expression.subs({c: 1, b[7]: 0}), *source, domain=sp.QQ).terms():
            exponent = [0]*13
            for e, j in zip(m, positions):
                exponent[j] = e
            polynomial[tuple(exponent)] = sp.QQ.convert(coefficient)
        result.append({'name': name, 'weight': weight, 'kind': 'S3',
                       'poly': polynomial})
    for f in nullcone:
        if f['name'] not in DUPLICATES:
            result.append(dict(f, kind='nullcone',
                               poly={m: sp.QQ.convert(c)
                                     for m, c in f['poly'].items()}))
    # This is an identity before passing to the slice.
    p57 = qs[4]*vs[6]-qs[6]*vs[4]
    bb = sp.symbols('bb0:9')
    kernels, dimensions = octic_kernels(bb)
    assert dimensions[:3] == [1, 2, 4]
    K43 = kernels[sum(dimensions[:2])+3].subs(
        dict(zip(bb, list(b)+[c**2])))
    assert sp.expand(s24-175616*K43) == 0
    assert sp.expand(p57-175616*qs[4]*K43) == 0
    assert len(result) == 47
    return result


def reverse_sparse_rank(columns):
    """Independent QQ elimination: reverse columns, highest pivot first."""
    pivots = {}
    for column in reversed(columns):
        vector = dict(column)
        while vector:
            pivot = max(vector)
            if pivot not in pivots:
                c = vector[pivot]
                pivots[pivot] = {m: v/c for m, v in vector.items()}
                break
            c = vector[pivot]
            for m, v in pivots[pivot].items():
                value = vector.get(m, sp.QQ.zero)-c*v
                if value:
                    vector[m] = value
                else:
                    vector.pop(m, None)
    return len(pivots)


def minimal_generators(forms, label, progress=True):
    start = monotonic()
    kept, rows, relations = [], [], []
    positions = [W.index(16-3*i) for i in range(6)]

    def degree(polynomial):
        degrees = {sum(m[i] for i in positions) for m in polynomial}
        assert len(degrees) == 1
        return degrees.pop()

    @lru_cache(None)
    def value(monomial):
        if not monomial:
            return {ZERO: sp.QQ.one}
        return mul(kept[monomial[0]]['poly'], value(monomial[1:]))

    for weight in sorted({f['weight'] for f in forms}):
        current = sorted([f for f in forms if f['weight'] == weight],
                         key=lambda f: (f['kind'] != 'S3', f['name']))

        @lru_cache(None)
        def monomials(k, first=0):
            if k == 0:
                return ((),)
            return tuple((i,)+tail for i in range(first, len(kept))
                         if kept[i]['weight'] <= k
                         for tail in monomials(k-kept[i]['weight'], i))

        products = monomials(weight)
        blocks = defaultdict(list)
        for m in products:
            p = value(m)
            blocks[degree(p)].append(
                (p, {'monomial': [kept[i]['name'] for i in m]}))
        for f in current:
            blocks[degree(f['poly'])].append(
                (f['poly'], {'candidate': f['name']}))
        selected = set()
        lower_rank = total_rank = 0
        block_rows = []
        for deg, block in sorted(blocks.items()):
            keys = sorted({m for p, _ in block for m in p})
            positions_of_monomials = {m: i for i, m in enumerate(keys)}
            entries = defaultdict(dict)
            for j, (p, _) in enumerate(block):
                for m, coefficient in p.items():
                    entries[positions_of_monomials[m]][j] = coefficient
            matrix = DomainMatrix(dict(entries), (len(keys), len(block)), sp.QQ)
            reduced, pivots = matrix.rref(method='GJ')
            rr = reduced.to_dod()
            lower_pivots = 0
            for j in pivots:
                if 'candidate' in block[j][1]:
                    selected.add(block[j][1]['candidate'])
                else:
                    lower_pivots += 1
            lower_rank += lower_pivots
            total_rank += len(pivots)
            assert reverse_sparse_rank([p for p, _ in block]) == len(pivots)
            assert reverse_sparse_rank(
                [p for p, meta in block if 'monomial' in meta]) == lower_pivots
            for j, (p, meta) in enumerate(block):
                if 'candidate' not in meta or j in pivots:
                    continue
                terms, check = [], defaultdict(lambda: sp.QQ.zero)
                for i, pivot in enumerate(pivots):
                    coefficient = rr.get(i, {}).get(j, sp.QQ.zero)
                    if coefficient:
                        target = block[pivot][1]
                        names = target.get('monomial', [target.get('candidate')])
                        terms.append([str(coefficient), names])
                        for m, c in block[pivot][0].items():
                            check[m] += coefficient*c
                assert {m: c for m, c in check.items() if c} == p
                relations.append({'eliminated': meta['candidate'],
                                  'weight': weight, 'terms': terms})
            block_rows.append({'quintic_degree': deg, 'columns': len(block),
                               'rank': len(pivots)})
        retained = [f for f in current if f['name'] in selected]
        kept.extend(retained)
        rows.append({'weight': weight, 'products': len(products),
                     'product_rank': lower_rank, 'rank_with_candidates': total_rank,
                     'candidates': [f['name'] for f in current],
                     'retained': [f['name'] for f in retained], 'blocks': block_rows})
    if progress:
        print(f'{label}: {len(forms)} candidates, {len(kept)} minimal, '
              f'QQ reverse audit PASS ({monotonic()-start:.3f}s)', flush=True)
    return {'field': 'QQ', 'label': label, 'input_count': len(forms),
            'minimal_count': len(kept),
            'minimal_generators': [{k: f[k] for k in ['name', 'weight', 'kind']}
                                  for f in kept],
            'rows': rows, 'eliminated_generators': relations,
            'independent_reverse_ranks_verified': True,
            'scope': 'Every weighted product in the lower retained generators. '
                     'The input finite set defines the algebra; this determines '
                     'its complete minimal generator count, not that of R.'}


def weight14_data(forms):
    """Construct the three source forms and verify their exact P identities."""
    forms = sorted([f for f in forms if f['name'] != 'p57'],
                   key=lambda f: (f['weight'], f['name']))
    a_positions = [W.index(16-3*i) for i in range(6)]

    def quintic_degree(polynomial):
        degrees = {sum(m[i] for i in a_positions) for m in polynomial}
        assert len(degrees) == 1
        return degrees.pop()

    degrees = [quintic_degree(f['poly']) for f in forms]
    a, b, c, _, _, deriv = construct_source()
    H = (28*a[1]*c**2-7*a[2]*b[7]+3*a[3]*b[6]
         -2*a[4]*b[5]+2*a[5]*b[4])
    source_forms = {
        'V14': a[5]*H,
        'E14': (10*a[5]**2*b[4]-10*a[4]*a[5]*b[5]+4*a[4]**2*b[6]
                +5*a[3]*a[5]*b[6]-7*a[3]*a[4]*b[7]+7*a[3]**2*c**2),
        'U14': (40*a[5]**2*b[4]-40*a[4]*a[5]*b[5]+12*a[4]**2*b[6]
                +30*a[3]*a[5]*b[6]-21*a[3]*a[4]*b[7]
                -35*a[2]*a[5]*b[7]+56*a[2]*a[4]*c**2)}
    positions = a_positions+[W.index(24-3*j) for j in range(7)]
    targets = {}
    source_weights = [4]*6+[6]*8+[3]
    source_ell = list(range(-4, 2))+list(range(-6, 2))+[1]
    for name, expression in source_forms.items():
        assert deriv(sp.expand(expression)) == 0
        for m in sp.Poly(expression, *(a+b+(c,)), domain=sp.QQ).monoms():
            assert sum(e*w for e, w in zip(m, source_weights)) == 14
            assert sum(e*w for e, w in zip(m, source_ell)) == 0
        polynomial = {}
        for m, coefficient in sp.Poly(
                expression.subs({c: 1, b[7]: 0}), *(a+b[:7]), domain=sp.QQ).terms():
            exponent = [0]*13
            for e, i in zip(m, positions):
                exponent[i] = e
            assert sum(e*w for e, w in zip(exponent, W)) == 14
            polynomial[tuple(exponent)] = sp.QQ.convert(coefficient)
        assert quintic_degree(polynomial) == 2
        targets[name] = polynomial

    # The faithful T chart also checks the three exact P-denominator identities.
    T = ring(','.join('t'+str(w) for w in W), sp.QQ)[0]
    base = {f['name']: T.from_dict(f['poly']) for f in forms}
    E, U, V = [T.from_dict(targets[name]) for name in ['E14', 'U14', 'V14']]
    P, x, y, q5 = [base[name] for name in ['p14', 'q1', 'q4', 'q5']]
    n = 2*x**3-y**2
    K = 2*x**2*base['p12']+y*base['p24']
    assert base['M2'] == 5760*E+1440*U+2880*V
    assert P*V == q5*n/2800
    assert P*U == -K/2
    assert P*E == P*base['M2']/5760+K/8-q5*n/5600

    return forms, degrees, source_forms, targets


def integrality14(forms, maximum_v=3, progress=True):
    """Exact monic tests: scope 5 adds V5, U5, and E4 to the legacy scopes."""
    assert maximum_v in {3, 4, 5}
    forms, degrees, source_forms, targets = weight14_data(forms)

    @lru_cache(None)
    def monomials(weight, first=0):
        if weight == 0:
            return ((),)
        return tuple((i,)+tail for i in range(first, len(forms))
                     if forms[i]['weight'] <= weight
                     for tail in monomials(weight-forms[i]['weight'], i))

    @lru_cache(None)
    def value(monomial):
        if not monomial:
            return {ZERO: sp.QQ.one}
        return mul(forms[monomial[0]]['poly'], value(monomial[1:]))

    rows = []
    for name, F in targets.items():
        maxima = {'V14': maximum_v, 'E14': 4 if maximum_v == 5 else 3,
                  'U14': 5 if maximum_v == 5 else 3}
        maximum = maxima[name]
        powers = [{ZERO: sp.QQ.one}, F]
        for _ in range(2, maximum+1):
            powers.append(mul(powers[-1], F))
        for m in range(1, maximum+1):
            columns = []
            all_columns = 0
            for j in range(m):
                for monomial in monomials(14*(m-j)):
                    all_columns += 1
                    if sum(degrees[i] for i in monomial)+2*j != 2*m:
                        continue
                    columns.append(mul(value(monomial), powers[j]))
            target = powers[m]
            keys = sorted({e for p in columns+[target] for e in p})
            row_of = {e: i for i, e in enumerate(keys)}
            entries = defaultdict(dict)
            for j, p in enumerate(columns+[target]):
                for exponent, coefficient in p.items():
                    entries[row_of[exponent]][j] = coefficient
            matrix = DomainMatrix(dict(entries), (len(keys), len(columns)+1), sp.QQ)
            _, pivots = matrix.rref(method='GJ')
            member = len(columns) not in pivots
            total = len(pivots)
            lower = total if member else total-1
            assert reverse_sparse_rank(columns) == lower
            assert reverse_sparse_rank(columns+[target]) == total
            expected = {1: (1, 2), 2: (9, 10), 3: (44, 45), 4: (193, 194), 5: (752, 753)}
            assert not member and (lower, total) == expected[m]
            row = {'target': name, 'degree': m, 'weight': 14*m,
                   'all_columns': all_columns, 'quintic_degree': 2*m,
                   'relevant_columns': len(columns), 'source_monomials': len(keys),
                   'coefficient_rank': lower, 'rank_with_target': total,
                   'monic_relation_exists': member}
            rows.append(row)
            if progress:
                print(f'{name}, monic degree {m}: QQ rank {lower}->{total}, '
                      f'{len(columns)} relevant columns', flush=True)
    return {
        'field': 'QQ', 'base': 'Bred with the 42 minimal generators',
        'target_sources': {name: str(f) for name, f in source_forms.items()},
        'source_D_and_bigradings_verified': True,
        'P_denominator_identities_verified': True,
        'J14_relation': 'J14=5760*E14+1440*U14+2880*V14',
        'P_times_V14': 'q5*n/2800',
        'P_times_U14': '-K37/2',
        'P_times_E14': 'P*J14/5760+K37/8-q5*n/5600',
        'method': 'All weighted products in the finite defining generators; '
                  'quintic-degree block; independent reverse QQ ranks. '
                  'A nonhomogeneous monic relation would give a relation of '
                  'the same degree by its weight-14m, quintic-degree-2m component.',
        'results': rows,
        'monic_degree_lower_bounds': {name: degree+1 for name, degree in maxima.items()},
        'scope': 'Exact ranges are listed in results; scope 5 tests V5,U5,E4. '
                 'No full R kernel is computed.'}


def module14(forms, maximum=5, progress=True):
    """The Bred-module fibre of C14=Bred[U14,V14], and exact reduction rules."""
    assert 2 <= maximum <= 5
    forms, degrees, _, targets = weight14_data(forms)
    T = ring(','.join('t'+str(w) for w in W), sp.QQ)[0]
    base = {f['name']: T.from_dict(f['poly']) for f in forms}
    E, U, V = [T.from_dict(targets[name]) for name in ['E14', 'U14', 'V14']]
    A = 500*base['Q4']+3*base['q1']**2
    J, q5 = base['M2'], base['q5']
    assert U*V**2 == 2*V**3+J*V**2/3360-q5**2*A/1960000
    assert V**3+(J/6720-U/2)*V**2-q5**2*A/3920000 == 0
    assert V**3+(E-J/10080)*V**2-q5**2*A/7840000 == 0
    up = [{ZERO: sp.QQ.one}, targets['U14']]
    vp = [{ZERO: sp.QQ.one}, targets['V14']]
    for _ in range(2, maximum+1):
        up.append(mul(up[-1], up[1]))
        vp.append(mul(vp[-1], vp[1]))

    @lru_cache(None)
    def uv(i, j):
        return mul(up[i], vp[j])

    @lru_cache(None)
    def monomials(weight, first=0):
        if weight == 0:
            return ((),)
        return tuple((i,)+tail for i in range(first, len(forms))
                     if forms[i]['weight'] <= weight
                     for tail in monomials(weight-forms[i]['weight'], i))

    @lru_cache(None)
    def value(monomial):
        if not monomial:
            return {ZERO: sp.QQ.one}
        return mul(forms[monomial[0]]['poly'], value(monomial[1:]))

    rows, relations = [], []
    selected = [{'u': 0, 'v': 0}]
    for m in range(1, maximum+1):
        columns, labels = [], []
        all_count = 0
        for k in range(m):
            for i in range(k+1):
                j = k-i
                for monomial in monomials(14*(m-k)):
                    all_count += 1
                    if sum(degrees[l] for l in monomial)+2*k != 2*m:
                        continue
                    columns.append(mul(value(monomial), uv(i, j)))
                    labels.append({'base_monomial': [forms[l]['name'] for l in monomial],
                                   'u_power': i, 'v_power': j})
        lower_count = len(columns)
        for i in range(m+1):
            columns.append(uv(i, m-i))
            labels.append({'base_monomial': [], 'u_power': i, 'v_power': m-i})
        keys = sorted({e for p in columns for e in p})
        position = {e: i for i, e in enumerate(keys)}
        entries = defaultdict(dict)
        for j, p in enumerate(columns):
            for e, c in p.items():
                entries[position[e]][j] = c
        matrix = DomainMatrix(dict(entries), (len(keys), len(columns)), sp.QQ)
        reduced, pivots = matrix.rref(method='GJ')
        rr = reduced.to_dod()
        lower_rank = sum(j < lower_count for j in pivots)
        total_rank = len(pivots)
        assert reverse_sparse_rank(columns[:lower_count]) == lower_rank
        assert reverse_sparse_rank(columns) == total_rank
        expected = {1: (1, 3), 2: (10, 13), 3: (54, 57),
                    4: (243, 246), 5: (956, 957)}
        assert (lower_rank, total_rank) == expected[m]
        new = [labels[j] for j in pivots if j >= lower_count]
        selected.extend({'u': f['u_power'], 'v': f['v_power']} for f in new)
        for j in range(lower_count, len(columns)):
            if j in pivots:
                continue
            relation, check = [], defaultdict(lambda: sp.QQ.zero)
            for i, pivot in enumerate(pivots):
                coefficient = rr.get(i, {}).get(j, sp.QQ.zero)
                if coefficient:
                    relation.append({'coefficient': str(coefficient), **labels[pivot]})
                    for e, c in columns[pivot].items():
                        check[e] += coefficient*c
            assert {e: c for e, c in check.items() if c} == columns[j]
            relations.append({'target': labels[j], 'total_degree': m,
                              'identity_target_equals': relation})
        row = {'total_degree': m, 'weight': 14*m, 'all_lower_columns': all_count,
               'relevant_lower_columns': lower_count, 'source_monomials': len(keys),
               'lower_rank': lower_rank, 'rank_with_pure_powers': total_rank,
               'module_indecomposables': total_rank-lower_rank, 'new_monomials': new}
        rows.append(row)
        if progress:
            print(f'C14 module degree {m}: rank {lower_rank}->{total_rank}, '
                  f'{total_rank-lower_rank} indecomposables', flush=True)
    return {
        'field': 'QQ', 'base': 'Bred', 'algebra': 'C14=Bred[U14,V14]',
        'maximum_total_degree': maximum, 'rows': rows,
        'module_monomials_selected': selected, 'relations': relations,
        'module_generator_lower_bound': len(selected),
        'mixed_cubic_verified': True,
        'monic_cubic_over_U': 'V^3+(J14/6720-U/2)*V^2-q5^2*A16/3920000=0',
        'monic_cubic_over_E': 'V^3+(E-J14/10080)*V^2-q5^2*A16/7840000=0',
        'A16': '500*Q4+3*q1^2',
        'minimal_module_generators_over_Bred_U_or_Bred_E': ['1', 'V', 'V^2'],
        'scope': 'The relative three-generator modules are not free of rank 3. '
                 'The Bred-module is checked only to the stated total degree; '
                 'no stopping beyond it is claimed.'}


def quadratic_coordinates(nullcone, progress=True):
    q = quadratic
    source = q.coordinates()
    assert q.verify_coordinates(source)
    lookup = {16-3*i: source[i] for i in range(6)}
    lookup.update({24-3*j: source[6+j] for j in range(7)})
    coordinates = [lookup[w] for w in W]

    @lru_cache(None)
    def powers(i, e):
        return coordinates[i]**e

    @lru_cache(None)
    def monomial(exponent):
        answer = q.Pair(1)
        for i, e in enumerate(exponent):
            if e:
                answer *= powers(i, e)
        return answer

    values, rows = {}, {}
    Z = q.Pair(210*(q.d**2+q.q1*q.P**2), 30*q.n**2)
    for form in sorted(nullcone, key=lambda f: (f['weight'], f['name'])):
        started = monotonic()
        value = q.Pair()
        for exponent, coefficient in form['poly'].items():
            value += sp.QQ.convert(coefficient)*monomial(tuple(exponent))
        q.verify_weight(value, form['weight'])
        zb = value.z_basis()
        assert q.Pair(zb.a)+Z*zb.b == value
        values[form['name']] = value
        row = {'name': form['name'], 'weight': form['weight'],
               'B_basis': value.record(), 'Z54_basis': zb.record(),
               'in_K': not bool(value.b)}
        row['B_common_denominator'] = q.common_denominator(row['B_basis'])
        row['Z_common_denominator'] = q.common_denominator(row['Z54_basis'])
        rows[form['name']] = row
        if progress:
            print(form['name'], form['weight'], row['Z_common_denominator'],
                  f'{monotonic()-started:.3f}s', flush=True)
    assert values['Q2'] == -q.q1/sp.QQ(5)
    assert values['Q3'] == q.q4/sp.QQ(25)
    assert values['M1'] == 36*q.q2
    assert values['K_2_0'] == q.q3/sp.QQ(224)
    assert values['M2'].z_basis().b == q.Fraction(96*q.q1, 0, 2)
    assert values['K_4_3'] == q.u7/sp.QQ(175616)
    values['K30_hat'] = values['K_5_1']+values['K_5_4']
    value = values['K30_hat']
    zb = value.z_basis()
    q.verify_weight(value, 30)
    assert q.Pair(zb.a)+Z*zb.b == value
    row = {'name': 'K30_hat', 'weight': 30, 'B_basis': value.record(),
           'Z54_basis': zb.record(), 'in_K': not bool(value.b)}
    row['B_common_denominator'] = q.common_denominator(row['B_basis'])
    row['Z_common_denominator'] = q.common_denominator(row['Z54_basis'])
    rows['K30_hat'] = row
    return values, rows


def relative_coefficients(values, rows):
    """Store r=E/E0, s=A-r*A0 with at most one additional q1 denominator."""
    q = quadratic
    A0 = values['M2'].z_basis().a
    result = {}

    def divide_q1(value):
        quotient, remainder = value.num.div(q.q1)
        if not remainder:
            value = q.Fraction(quotient, value.p, value.n)
            exponent = 0
        else:
            exponent = 1
        return {'q1_order': exponent, **value.record()}

    for name, value in values.items():
        if name in DUPLICATES or name in REMOVED:
            continue
        zb = value.z_basis()
        # E/E0 = (E*n^2/96)/q1; coefficients of 1 and Z remain separated.
        R = zb.b*(q.n**2/sp.QQ(96))
        S = q.q1*zb.a-R*A0
        result[name] = {'name': name, 'weight': rows[name]['weight'],
                        'A': zb.a.record(), 'E': zb.b.record(),
                        'r': divide_q1(R), 's': divide_q1(S)}
        assert value*q.q1 == values['M2']*R+q.Pair(S)
    assert len(result) == 15
    assert result['M2']['r']['numerator'] == '1'
    return result


def saturation_inputs(values, relative):
    """Explicit 84 polynomial inputs in 42 variables, with exact QQ checks.

    Polynomial strings retain products by powers of q1,q5,P,n rather than
    expanding them.  They are finite polynomial expressions, not rational
    functions or a claimed Groebner basis.  The full kernel is their
    saturation by Delta=q1*q5*P*n.
    """
    q = quadratic
    additional = sorted(relative, key=lambda name:
                        (name != 'M2', relative[name]['weight'], name))
    minor_names = ['p'+str(i)+str(j) for i, j in combinations(range(1, 8), 2)
                   if (i, j) != (5, 7)]
    names = ([f'q{i}' for i in range(1, 8)]+minor_names
             +['X_'+name for name in additional])
    formal, *variables = ring(','.join(names), sp.QQ)
    g = dict(zip(names, variables))
    positions = {name: i for i, name in enumerate(names)}
    weights = dict(zip(names[:7], Q_WEIGHTS))
    weights.update({'p'+str(i)+str(j): Q_WEIGHTS[i-1]+Q_WEIGHTS[j-1]+3
                    for i, j in combinations(range(1, 8), 2) if (i, j) != (5, 7)})
    weights.update({'X_'+name: relative[name]['weight'] for name in additional})
    weight_vector = [weights[name] for name in names]
    assert len(names) == 42
    factor_names = ['q1', 'q5', 'p14', '(2*q1**3-q4**2)']
    factor_weights = [8, 13, 23, 24]
    # u7=p57/q5=175616*X_K_4_3 after the exact generator elimination.
    substitutions = [('p15', -1), ('p25', -1), ('p35', -1),
                     ('p45', -1), ('p56', 1), ('X_K_4_3', 175616)]

    def globalize(coefficient, q1_order=0):
        """Clear the chart denominators and check the full inverse substitution."""
        coefficient = q.scalar(coefficient)
        if q1_order:
            quotient, remainder = coefficient.num.div(q.q1)
            if not remainder:
                coefficient = q.Fraction(quotient, coefficient.p, coefficient.n)
                q1_order -= 1
        pole = max([0]+[sum(m[7:12])-m[4] for m in coefficient.num])
        terms = {}
        for m, c in coefficient.num.items():
            exponent = list(m[:7])+[0]*(len(names)-7)
            exponent[4] += pole-sum(m[7:12])
            for e, (name, scale) in zip(m[7:], substitutions):
                exponent[positions[name]] += e
                c *= scale**e
            assert exponent[4] >= 0
            terms[tuple(exponent)] = terms.get(tuple(exponent), sp.QQ.zero)+c
        numerator = formal.from_dict(terms)
        # Every global numerator here only uses q_i,p_i5 and X_K_4_3,
        # so its inverse substitution is a monomial operation, without gcds.
        inverse = defaultdict(lambda: sp.QQ.zero)
        allowed = set(range(7)) | {positions[name] for name, _ in substitutions}
        for m, c in numerator.items():
            assert all(not e for i, e in enumerate(m) if i not in allowed)
            exponent = list(m[:7])+[0]*6
            for j, (name, scale) in enumerate(substitutions):
                e = m[positions[name]]
                exponent[7+j] += e
                if j < 5:
                    exponent[4] += e
                    c *= scale**e
                else:
                    c /= sp.QQ(scale)**e
            inverse[tuple(exponent)] += c
        assert q.poly.from_dict(dict(inverse)) == coefficient.num*q.q5**pole
        return numerator, (q1_order, pole, coefficient.p, coefficient.n)

    inputs = []

    def append_equation(name, kind, terms, value_weight):
        """terms=(globalized coefficient, additional variable, its power)."""
        common = tuple(max(item[0][1][i] for item in terms) for i in range(4))
        target = value_weight+sum(e*w for e, w in zip(common, factor_weights))
        pieces = []
        for (numerator, denominator), variable, power in terms:
            if not numerator:
                continue
            missing = tuple(a-b for a, b in zip(common, denominator))
            extra_weight = sum(e*w for e, w in zip(missing, factor_weights))
            if variable:
                extra_weight += power*weights[variable]
            assert all(sum(e*w for e, w in zip(m, weight_vector))+extra_weight
                       == target for m in numerator)
            factors = ['('+str(numerator.as_expr())+')']
            factors += [name+'**'+str(e) for name, e in zip(factor_names, missing) if e]
            if variable:
                factors.append(variable if power == 1 else variable+'**'+str(power))
            pieces.append('*'.join(factors))
        inputs.append({'name': name, 'kind': kind, 'weight': target,
                       'clearing_orders_q1_q5_P_n': list(common),
                       'polynomial': ' + '.join(pieces) or '0'})

    # The seventy Pluecker inputs use p57=175616*q5*X_K_4_3 from the start.
    p = {(0, i): g['q'+str(i)] for i in range(1, 8)}
    p.update({(i, j): g['p'+str(i)+str(j)]
              for i, j in combinations(range(1, 8), 2) if (i, j) != (5, 7)})
    p[5, 7] = 175616*g['q5']*g['X_K_4_3']
    qs = list(q.poly.gens[:7])
    us = [q.u1, q.u2, q.u3, q.u4, q.poly.zero, q.u6, q.u7]
    local = {(0, i): qs[i-1] for i in range(1, 8)}
    local.update({(i, j): qs[i-1]*us[j-1]-qs[j-1]*us[i-1]
                  for i, j in combinations(range(1, 8), 2)})
    for i, j, k, ell in combinations(range(8), 4):
        polynomial = p[i, j]*p[k, ell]-p[i, k]*p[j, ell]+p[i, ell]*p[j, k]
        assert (local[i, j]*local[k, ell]-local[i, k]*local[j, ell]
                + local[i, ell]*local[j, k]) == 0
        degrees = {sum(e*w for e, w in zip(m, weight_vector)) for m in polynomial}
        assert len(degrees) == 1
        inputs.append({'name': f'Pl_{i}{j}{k}{ell}', 'kind': 'Pluecker',
                       'weight': degrees.pop(), 'polynomial': str(polynomial.as_expr())})

    A0 = values['M2'].z_basis().a
    E0 = q.Fraction(96*q.q1, 0, 2)
    for name in additional:
        if name in {'M2', 'K_4_3'}:
            continue
        zb = values[name].z_basis()
        R = zb.b*(q.n**2/sp.QQ(96))
        S = q.q1*zb.a-R*A0
        assert values[name]*q.q1 == values['M2']*R+q.Pair(S)
        append_equation('L_'+name, 'linear', [
            (globalize(1), 'X_'+name, 1),
            (globalize(-R, 1), 'X_M2', 1),
            (globalize(-S, 1), None, 0)], relative[name]['weight'])

    Z = q.Pair(210*(q.d**2+q.q1*q.P**2), 30*q.n**2)
    norm = Z*Z
    assert not norm.b
    # Check the global G134 normalization independently of the quadratic formula.
    p15, p25, p45 = -q.q5*q.u1, -q.q5*q.u2, -q.q5*q.u4
    d40 = 2*q.q1**2*p15-q.q4*p45
    G = (q.q3*q.n**4*q.q5**2-70*p25*q.P*q.n**3*q.q5
         -210*q.q2*d40*q.P*q.n**2*q.q5
         +2940*q.P**2*(4*q.q1*d40**2+4*p15*d40*q.n
                       +q.q1**2*q.P**2*q.q5**2))
    quotient, remainder = (15*G).div(q.q5**2)
    assert not remainder and norm.a == quotient
    constant = A0**2-E0**2*norm.a
    assert values['M2']**2-values['M2']*(2*A0)+constant == 0
    append_equation('Q_M2', 'quadratic', [
        (globalize(1), 'X_M2', 2),
        (globalize(-2*A0), 'X_M2', 1),
        (globalize(constant), None, 0)], 28)
    assert len(inputs) == 84
    return {
        'variables': names,
        'additional_variable_map': {'X_'+name: name for name in additional},
        'eliminated_variable': 'p57=175616*q5*X_K_4_3',
        'saturating_polynomial': 'q1*q5*p14*(2*q1**3-q4**2)',
        'kernel': '(the 84 input polynomials):(q1*q5*p14*(2*q1**3-q4**2))^infinity',
        'equivalent_elimination': 'Add 1-t*Delta and eliminate the new variable t.',
        'polynomial_syntax': 'Python/SymPy rational polynomial expressions; ** is power.',
        'input_counts': {'Pluecker': 70, 'linear': 13, 'quadratic': 1, 'total': 84},
        'all_global_numerators_round_trip_verified': True,
        'all_homogeneous_weights_and_field_identities_verified': True,
        'G134_norm_identity_verified': True,
        'saturation_Groebner_basis_computed': False,
        'normalization_computed': False,
        'inputs': inputs}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, help='Full reproducible coefficient JSON.')
    parser.add_argument('--summary', type=Path, help='Small ranks and pole-profile JSON.')
    parser.add_argument('--minimal-only', action='store_true',
                        help='Skip quadratic coefficients; verify exact minimality only.')
    parser.add_argument('--integrality14', type=int, nargs='?', const=3,
                        choices=[3, 4, 5],
                        help='Also exclude monic degrees <=3 for E14,U14,V14; '
                             'value 4 tests V4 only; value 5 adds V5,U5,E4.')
    parser.add_argument('--quiet', action='store_true')
    parser.add_argument('--module14', type=int, nargs='?', const=5, choices=[2, 3, 4, 5],
                        help='Compute the C14/Bred module fibre through this U/V degree.')
    args = parser.parse_args()
    start = monotonic()
    nullcone = nullcone_equations()
    forms = source_candidates(nullcone)
    reduced = reduced_forms(forms)
    assert len(reduced) == 43
    original_minimal = minimal_generators(forms, 'original', not args.quiet)
    reduced_minimal = minimal_generators(reduced, 'reduced', not args.quiet)
    assert original_minimal['minimal_count'] == 46
    assert reduced_minimal['minimal_count'] == 42
    expected = [{'eliminated': 'p57', 'weight': 37,
                 'terms': [['175616', ['q5', 'K_4_3']]]}]
    assert original_minimal['eliminated_generators'] == expected
    assert reduced_minimal['eliminated_generators'] == expected
    result = {'date': date.today().isoformat(), 'field': 'QQ',
              'source': 'compute_even_module.nullcone_equations and verify_plucker',
              'original': original_minimal, 'reduced': reduced_minimal,
              'source_p57_identity_verified': True,
              'p57_identity': 'p57=175616*q5*K_4_3'}
    summary = dict(result)
    if args.integrality14:
        integral = integrality14(reduced, args.integrality14, not args.quiet)
        result['integrality14'] = summary['integrality14'] = integral
    if args.module14:
        module = module14(reduced, args.module14, not args.quiet)
        result['module14'] = summary['module14'] = module
    if not args.minimal_only:
        values, rows = quadratic_coordinates(nullcone, not args.quiet)
        relative = relative_coefficients(values, rows)
        saturation = saturation_inputs(values, relative)
        result.update({'coefficient_variables': list(map(str, quadratic.poly.symbols)),
                       'quadratic_coordinates': rows,
                       'reduced_relative_coefficients': relative,
                       'saturated_presentation': saturation,
                       'all_reconstruction_weights_basis_changes_verified': True,
                       'all_relative_identities_verified': True})
        summary.update({
            'original_nullcone_count': 23, 'reduced_additional_count': 15,
            'quadratic_profiles': [{k: row[k] for k in
                                   ['name', 'weight', 'in_K',
                                    'B_common_denominator', 'Z_common_denominator']}
                                  for row in rows.values()],
            'all_reconstruction_weights_basis_changes_verified': True,
            'all_relative_identities_verified': True,
            'saturated_presentation': {
                key: value for key, value in saturation.items()
                if key not in {'inputs', 'variables', 'additional_variable_map'}}})
    result['seconds'] = summary['seconds'] = round(monotonic()-start, 3)
    for path, data in [(args.output, result), (args.summary, summary)]:
        if path:
            with path.open('w') as stream:
                json.dump(data, stream, indent=2)
                stream.write('\n')
    print(json.dumps({'original_minimal': 46, 'reduced_minimal': 42,
                      'quadratic_coordinates': not args.minimal_only,
                      'seconds': result['seconds']}, sort_keys=True))


if __name__ == '__main__':
    main()
