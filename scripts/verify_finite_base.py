#!/usr/bin/env python3
"""Small exact certificates for reduced finite bases of e14, 2026-11-27.

Run from the repository root: python scripts/verify_finite_base.py
This imports only the fixed octic-kernel and transvectant definitions,
and does not run the 58-weight kernel calculation.
The assertions certify polynomial identities and chart ideal memberships;
the nullcone argument and finite/birational conclusion are in
papers/sections/invariants.tex. The smaller rings need not equal the original
B_fin. Minimality among arbitrary added forms is not asserted here.
"""
from pathlib import Path
import argparse
import json
import sympy as sp

from verify_nullcone import octic_kernels, transvectant


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--output', type=Path,
                        help='optional JSON certificate output; no file by default')
    args = parser.parse_args()
    a = sp.symbols('a0:6')
    b = sp.symbols('b0:9')
    c, u, v, BB, CC = sp.symbols('c u v B C')
    kernels, dimensions = octic_kernels(b)
    offsets = {d: sum(dimensions[:d-2]) for d in range(2, 8)}
    labels = [(2, 0), (3, 1), (4, 3), (5, 1), (5, 4), (6, 9),
              (7, 11), (7, 12)]
    octics = {f'K{d}_{i}': kernels[offsets[d]+i] for d, i in labels}
    h18 = (5*b[5]**2*b[7] - 12*b[4]*b[6]*b[7]
           - 8*b[4]*b[5]*b[8] + 21*b[3]*b[7]**2
           + 36*b[3]*b[6]*b[8] - 196*b[2]*b[7]*b[8]
           + 784*b[1]*b[8]**2)
    k_hat = octics['K5_1'] + octics['K5_4']
    chart1 = {b[8]: 1, b[7]: 0}
    chart2 = {b[8]: 0, b[7]: 1, b[6]: 0}

    keep44 = ['K2_0', 'K3_1', 'K4_3', 'K5_1', 'K5_4', 'K6_9', 'K7_12']
    gens44 = [octics[k] for k in keep44] + [h18]
    gb44 = sp.groebner([p.subs(chart1) for p in gens44], *b[:7],
                      order='lex', domain=sp.QQ)
    assert gb44.reduce(sp.expand(octics['K7_11'].subs(chart1)**2))[1] == 0
    assert len(gb44.polys) == 11

    gens43 = [octics[k] for k in ['K2_0', 'K3_1', 'K4_3', 'K6_9', 'K7_12']]
    gens43 += [k_hat, h18]
    gb43 = sp.groebner([p.subs(chart1) for p in gens43], *b[:7],
                      order='lex', domain=sp.QQ)
    powers43 = {'K5_1': 3, 'K5_4': 3, 'K7_11': 2}
    for k, exponent in powers43.items():
        assert gb43.reduce(sp.expand(octics[k].subs(chart1)**exponent))[1] == 0
    assert len(gb43.polys) == 13
    gb43_second = sp.groebner([p.subs(chart2) for p in gens43], *b[:6],
                             order='lex', domain=sp.QQ)
    assert list(gb43_second) == list(b[:6])
    assert sp.expand(octics['K2_0'].subs({b[8]: 0, b[7]: 0})
                     - sp.Rational(15, 56)*b[6]**2) == 0

    # On the finite sevenfold-root chart the three retained mixed forms
    # and q5 substitute for the two omitted original mixed forms.
    source = lambda p: sp.expand(p.subs({u: 1, v: 0}))
    f3 = sum(a[i]*u**i*v**(5-i) for i in range(4))
    g7 = BB*u**8 + CC*u**7*v
    hh = transvectant(g7, g7, 2, u, v)
    assert hh == -98*CC**2*u**12
    m16 = source(transvectant(f3, g7**2, 5, u, v))
    m22 = source(transvectant(f3, g7*hh, 5, u, v))
    m28 = source(transvectant(f3, hh**2, 5, u, v))
    j14 = source(transvectant(f3**2, g7, 4, u, v))
    normal_constants = {}
    normal_tests = [
        ('M16_Czero', m16.subs(CC, 0), a[0]*BB**2),
        ('M28', m28, a[0]*CC**4),
        ('M22_after_a0', m22.subs(a[0], 0), a[1]*CC**3),
        ('M16_after_a0_a1', m16.subs({a[0]: 0, a[1]: 0}), a[2]*CC**2),
        ('J14_Czero', j14.subs(CC, 0), a[3]**2*BB),
    ]
    for name, polynomial, target in normal_tests:
        ratio = sp.cancel(polynomial/target)
        assert ratio.is_Rational and ratio != 0
        normal_constants[name] = str(ratio)
    h_source = 28*a[1]*b[8] - 7*a[2]*b[7] + 3*a[3]*b[6] - 2*a[4]*b[5] + 2*a[5]*b[4]
    source_q = [
        2*a[4]**2-5*a[3]*a[5],
        -56*a[2]*b[8]+21*a[3]*b[7]-12*a[4]*b[6]+10*a[5]*b[5],
        4*(56*b[4]*b[8]-35*b[5]*b[7]+15*b[6]**2),
        25*a[2]*a[5]**2-15*a[3]*a[4]*a[5]+4*a[4]**3,
        560*c*h_source,
        4*c*a[5]*(5*a[5]*b[3]-4*a[4]*b[4]+5*a[3]*b[5]
                   -10*a[2]*b[6]+35*a[1]*b[7]-280*a[0]*b[8]),
        4*c*h18,
    ]
    s24 = (6*b[6]**4-28*b[5]*b[6]**2*b[7]-49*b[5]**2*b[7]**2
           +112*b[5]**2*b[6]*b[8]+196*b[4]*b[6]*b[7]**2
           -224*b[4]*b[6]**2*b[8]-343*b[3]*b[7]**3
           +2744*b[2]*b[7]**2*b[8]-21952*b[1]*b[7]*b[8]**2
           +175616*b[0]*b[8]**3)
    assert sp.expand(s24-175616*octics['K4_3']) == 0
    v5, v7 = -140*b[7]*h_source, -b[7]*h18+s24
    p57 = source_q[4]*v7-source_q[6]*v5
    assert sp.expand(p57-175616*source_q[4]*octics['K4_3']) == 0
    substitution = {a[4]: 0, a[5]: 0, b[8]: BB, b[7]: CC,
                    **{b[i]: 0 for i in range(7)}}
    assert sp.expand(source_q[1].subs(substitution)
                     - (-56*a[2]*BB+21*a[3]*CC)) == 0
    assert sp.expand(source_q[4].subs(substitution).subs(CC, 0)
                     - 15680*c*a[1]*BB) == 0

    p = a[4]/(5*a[5])
    quintics = {
        f'Q{r}': sp.Poly(sp.cancel(a[5]**(r-1)*sum(
            sp.binomial(i, 5-r)*a[i]*(-p)**(i-5+r)
            for i in range(5-r, 6))), *a, domain=sp.QQ).as_expr()
        for r in range(2, 6)
    }

    # Each retained original form is individually necessary if only a
    # subset of the original23 may be appended to the entire S3.
    # All computations use rational points (the displayed family parameter=1).
    witness_data = [
        ('Q4', {5: 1, 1: 1}, {}, 0, 'x^5+x', '0'),
        ('Q5', {5: 1, 0: 1}, {}, 0, 'x^5+1', '0'),
    ]
    for n in range(2, 7):
        witness_data.append((f'J{4*n+6}', {5: 1}, {6-n: 1}, 0,
                             'x^5', f'x^{6-n}'))
    witness_data += [
        ('M16', {0: 1}, {8: 1}, 1, '1', 'x^8'),
        ('M22', {1: 1}, {7: 1}, 0, 'x', 'x^7'),
        ('M28', {0: 1}, {7: 1}, 0, '1', 'x^7'),
        ('K3_1', {}, {7: 1, 4: 1}, 0, '0', 'x^7+x^4'),
        ('K4_3', {}, {7: 1, 3: 1}, 0, '0', 'x^7+x^3'),
        ('K5_1', {}, {8: 1, 3: 1}, 1, '0', 'x^8+x^3'),
        ('K5_4', {}, {7: 1, 2: 1}, 0, '0', 'x^7+x^2'),
        ('K6_9', {}, {7: 1, 1: 1}, 0, '0', 'x^7+x'),
        ('K7_12', {}, {7: 1, 0: 1}, 0, '0', 'x^7+1'),
    ]
    witnesses = []
    for target, av, bv, cv, f_name, g_name in witness_data:
        at = {a[i]: sp.Integer(av.get(i, 0)) for i in range(6)}
        bt = {b[i]: sp.Integer(bv.get(i, 0)) for i in range(9)}
        point = {**at, **bt, c: sp.Integer(cv)}
        assert bt[b[8]] == cv**2
        assert all(q.subs(point) == 0 for q in source_q)
        ff = sum(at[a[i]]*u**i*v**(5-i) for i in range(6))
        gg = sum(bt[b[i]]*u**i*v**(8-i) for i in range(9))
        hh = transvectant(gg, gg, 2, u, v)
        values = {name: pp.subs(point) for name, pp in {**quintics, **octics}.items()}
        values.update({f'J{4*n+6}': source(transvectant(ff**n, gg, n+2, u, v))
                       for n in range(1, 7)})
        values.update({
            'M16': source(transvectant(ff, gg**2, 5, u, v)),
            'N26': source(transvectant(ff**2, gg**3, 8, u, v)),
            'M28': source(transvectant(ff, hh**2, 5, u, v)),
            'M22': source(transvectant(ff, gg*hh, 5, u, v)),
            'N16': source(transvectant(ff, hh, 3, u, v)),
        })
        assert len(values) == 23
        nonzero = {name: str(value) for name, value in values.items() if value != 0}
        assert list(nonzero) == [target], (target, nonzero)
        witnesses.append({'target': target, 'f': f_name, 'g': g_name,
                          'c': cv, 'nonzero_original23': nonzero,
                          'q1_to_q7': 'all zero'})

    extra43 = ['Q4', 'Q5', 'J14', 'J18', 'J22', 'J26', 'J30',
               'M16', 'M22', 'M28', 'K3_1', 'K4_3', 'Khat30', 'K6_9', 'K7_12']
    assert len(extra43) == 15 and len(witnesses) == 16
    output = {
        'date': '2026-11-27',
        'status': 'exact QQ polynomial checks PASS; see TeX for geometric argument',
        'scope': 'changed finite birational intermediate rings, not equality with old Bfin',
        'octics44_chart1_GB': [str(p) for p in gb44],
        'octics44_power_membership': {'K7_11': 2},
        'octics43_chart1_GB': [str(p) for p in gb43],
        'octics43_power_membership': powers43,
        'octics43_chart2_GB': [str(p) for p in gb43_second],
        'octics_chart2_restrictions': {name: str(sp.factor(p.subs(chart2)))
                                     for name, p in octics.items()},
        'mixed_normal_forms': {'M16': str(m16), 'M22': str(m22),
                               'M28': str(m28), 'J14': str(j14)},
        'mixed_nonzero_constants': normal_constants,
        'omission_witnesses': witnesses,
        'extra43': extra43,
        'candidate_counts': {'subset_base': 44, 'linear_combination_base': 43},
        'p57_redundancy': 'p57=175616*q5*K4_3',
        'generator_upper_bounds': {'subset_base': 43, 'linear_combination_base': 42},
        'maximum_weight': 42,
        'warning': 'No assertion that all R is generated in weight at most42, '
                   'or that the displayed counts are minimal for arbitrary choices.',
    }
    if args.output is not None:
        args.output.write_text(json.dumps(output, ensure_ascii=False, indent=2)+'\n')
    print(json.dumps({'status': 'PASS', 'witnesses': len(witnesses),
                      'GB_sizes': [len(gb44.polys), len(gb43.polys)],
                      'maximum_weight': 42, 'output': str(args.output) if args.output else None}, ensure_ascii=False))


if __name__ == '__main__':
    main()
