#!/usr/bin/env python3
"""Exact verification for ten- and fifteen-form Pluecker subalgebras of E14.

Without arguments, all source expressions and checks are self-contained.
With --invariants, also check the embedding into the bounded presentation
from compute_invariants.py --max-weight 40.  This optional path assumes that
the input minimal generators and relations through weight 40 were already
verified; it does not recompute their full kernels or prove completeness
above that weight.  The input SHA256 is included in the result.
"""
import argparse
from collections import defaultdict
from functools import lru_cache
import hashlib
import json
from itertools import combinations
from pathlib import Path
import sympy as sp
from sympy.polys.matrices import DomainMatrix


def rank(polynomials, rows=None):
    """Exact sparse column rank, for source or formal-generator monomials."""
    if not polynomials:
        return 0
    if rows is None:
        rows = sorted({m for polynomial in polynomials for m in polynomial})
    positions = {m: i for i, m in enumerate(rows)}
    entries = defaultdict(dict)
    for j, polynomial in enumerate(polynomials):
        for m, coefficient in polynomial.items():
            if coefficient:
                entries[positions[m]][j] = sp.QQ(coefficient)
    matrix = DomainMatrix(dict(entries), (len(rows), len(polynomials)), sp.QQ)
    return len(matrix.rref(method='GJ')[1])


def verify_input(path, source_variables, source_forms, symbols, relations, extended=None):
    """Check the ten indecomposables and five minimal relations in full R."""
    # Reuse the existing source-polynomial arithmetic; no T-chart evaluation.
    from compute_boundary_module import derivative, mul

    raw = path.read_bytes()
    data = json.loads(raw)
    ks = [4]*6 + [6]*8 + [3]
    hs = [i-4 for i in range(6)] + [i-6 for i in range(8)] + [1]
    assert data['variables'] == [f'f{i}' for i in range(6)] + [f'g{i}' for i in range(8)] + ['c']
    assert data['weights'] == ks and data['torus_weights'] == [2*h for h in hs]
    dimensions = {row['weight']: row for row in data['dimensions']}
    assert all(k in dimensions for k in range(1, 41)), 'input must cover weight 40'
    generators = [g for g in data['generators'] if g['weight'] <= 40]
    minimal = [r for r in data['minimal_relations'] if r['weight'] <= 40]
    assert len(generators) == sum(dimensions[k]['new_generators'] for k in range(1, 41))
    assert len(minimal) == sum(dimensions[k]['minimal_relations'] for k in range(1, 41))
    index = {g['name']: i for i, g in enumerate(generators)}
    assert len(index) == len(generators)
    weights = [g['weight'] for g in generators]
    assert min(weights) == 8
    source = []
    a_degrees = []
    for generator in generators:
        polynomial, differentiated = defaultdict(int), defaultdict(int)
        for coefficient, exponent in generator['terms']:
            assert isinstance(coefficient, int)
            assert len(exponent) == 15 and all(isinstance(e, int) and e >= 0 for e in exponent)
            assert sum(e*w for e, w in zip(exponent, ks)) == generator['weight']
            assert sum(e*h for e, h in zip(exponent, hs)) == 0
            polynomial[tuple(exponent)] += coefficient
            for m, factor in derivative(exponent).items():
                differentiated[m] += coefficient*factor
        polynomial = {m: c for m, c in polynomial.items() if c}
        assert polynomial and not any(differentiated.values()), generator['name']
        degrees = {sum(m[:6]) for m in polynomial}
        assert len(degrees) == 1
        source.append(polynomial)
        a_degrees.append(degrees.pop())

    @lru_cache(None)
    def monomials(weight, start=0):
        if weight == 0:
            return ((),)
        return tuple((j,)+tail for j in range(start, len(weights)) if weights[j] <= weight
                     for tail in monomials(weight-weights[j], j))

    @lru_cache(None)
    def evaluate(monomial):
        if not monomial:
            return {(0,)*15: 1}
        return mul(source[monomial[0]], evaluate(monomial[1:]))

    def value(polynomial):
        result = defaultdict(int)
        for monomial, coefficient in polynomial.items():
            for exponent, factor in evaluate(monomial).items():
                result[exponent] += coefficient*factor
        return {m: c for m, c in result.items() if c}

    F = {name: sp.Symbol(name) for name in index}
    formal_variables = list(F.values())

    def formal(expression):
        polynomial = sp.Poly(sp.expand(expression), *formal_variables, domain=sp.ZZ)
        return {tuple(i for i, e in enumerate(m) for _ in range(e)): int(c)
                for m, c in polynomial.terms() if c}

    # These formulas fix the normalization, including decomposable corrections.
    expressions = [
        F['F8_1'], F['F10_1'], 4*F['F12_1'], F['F12_2'],
        -F['F21_3']+2*F['F21_4'],
        -F['F23_2']+5*F['F23_3'], 5*F['F23_5'],
        -8*F['F25_4']+4*F['F25_7'],
        -2*F['F8_1']*F['F17_1']+2*F['F25_8']-2*F['F25_9'],
        -4*F['F8_1']*F['F19_2']+2*F['F27_5']-10*F['F27_7']]
    forms = [formal(expression) for expression in expressions]
    form_weights = [8, 10, 12, 12, 21, 23, 23, 25, 25, 27]
    for polynomial, expected in zip(forms, source_forms):
        assert value(polynomial) == sp.Poly(expected, *source_variables).as_dict()

    indecomposables = []
    for weight in sorted(set(form_weights)):
        products = [evaluate(m) for m in monomials(weight) if len(m) >= 2]
        selected = [value(f) for f, w in zip(forms, form_weights) if w == weight]
        before, after = rank(products), rank(products+selected)
        assert after-before == len(selected), ('indecomposables', weight)
        indecomposables.append({'weight': weight, 'decomposable_rank': before,
                               'rank_with_forms': after, 'independent_classes': len(selected)})

    def read_relation(relation):
        result = defaultdict(int)
        for coefficient, names in relation['terms']:
            assert isinstance(coefficient, int)
            monomial = tuple(sorted(index[name] for name in names))
            assert sum(weights[j] for j in monomial) == relation['weight']
            result[monomial] += coefficient
        return {m: c for m, c in result.items() if c}

    parsed = [read_relation(relation) for relation in minimal]
    substituted = [formal(r.subs(dict(zip(symbols, expressions)), simultaneous=True))
                   for r in relations]
    matches = []
    for polynomial, relation_index, factor in zip(substituted, [24, 25, 72, 168], [-1, -1, -1, -2]):
        assert polynomial == {m: factor*c for m, c in parsed[relation_index].items()}
        matches.append({'minimal_relation_index': relation_index, 'factor': factor})

    # At weight48 every coefficient of an older relation has weight >=8.
    # Therefore only the preverified relations through weight40 are needed.
    def a_degree(monomial):
        return sum(a_degrees[j] for j in monomial)

    pfaffian = substituted[4]
    assert {a_degree(m) for m in pfaffian} == {6}
    assert not value(pfaffian)
    rows = [m for m in monomials(48) if a_degree(m) == 6]
    lower = []
    for relation, polynomial in zip(minimal, parsed):
        degrees = {a_degree(m) for m in polynomial}
        assert len(degrees) == 1
        degree = degrees.pop()
        for multiplier in monomials(48-relation['weight']):
            if degree+a_degree(multiplier) == 6:
                lower.append({tuple(sorted(m+multiplier)): c for m, c in polynomial.items()})
    before, after = rank(lower, rows), rank(lower+[pfaffian], rows)
    assert (len(rows), len(lower), before, after) == (989, 472, 417, 418)
    result = {'input': str(path), 'input_sha256': hashlib.sha256(raw).hexdigest(),
            'dependency': 'The supplied minimal presentation through weight 40 is preverified; old full kernels are not recomputed.',
            'input_generators_checked': len(generators), 'input_minimal_relations_used': len(minimal),
            'input_generator_D_and_gradings': True, 'source_formula_matches': 10,
            'indecomposable_checks': indecomposables,
            'relation_index_base': 0, 'minimal_relation_matches': matches,
            'fifth_pfaffian': {'weight': 48, 'quintic_degree': 6, 'formal_monomials': len(rows),
                              'lower_columns': len(lower), 'lower_rank': before,
                              'rank_with_pfaffian': after, 'minimal_in_full_R': True}}
    if extended is not None:
        six_forms, six_symbols, six_relations = extended
        pairs = list(combinations(range(6), 2))
        expression_map = dict(zip(combinations(range(5), 2), expressions))
        expression_map.update({
            (0, 5): 560*F['F13_1'],
            (1, 5): 2*F['F8_1']*F['F16_1']+50*F['F10_1']*F['F14_3']
                    -F['F24_5']+15*F['F24_6']+150*F['F24_8']-5*F['F24_9'],
            (2, 5): 24*F['F8_1']*F['F18_1']+160*F['F12_1']*F['F14_3']
                    -8*F['F26_4']-40*F['F26_9']+60*F['F26_10'],
            (3, 5): 200*F['F28_4']+60*F['F28_9']-20*F['F28_11'],
            (4, 5): F['F8_1']*(-4*F['F8_1']*F['F12_1']+2*F['F20_2']
                    -15*F['F20_3']-50*F['F20_5']+5*F['F20_6'])
                    -100*F['F14_3']*(4*F['F14_1']-F['F14_2'])})
        six_expressions = [expression_map[ij] for ij in pairs]
        for expression, expected in zip(six_expressions, six_forms):
            assert value(formal(expression)) == sp.Poly(expected, *source_variables).as_dict()
        new_classes = []
        for weight, indices, expected_dimension in ((13, [(0, 5)], 1), (24, [(1, 5)], 1),
                                                    (26, [(2, 5)], 1),
                                                    (28, [(3, 5), (4, 5)], 1)):
            products = [evaluate(m) for m in monomials(weight) if len(m) >= 2]
            selected = [value(formal(expression_map[ij])) for ij in indices]
            before, after = rank(products), rank(products+selected)
            assert after-before == expected_dimension
            new_classes.append({'weight': weight, 'forms': indices,
                                'decomposable_rank': before, 'rank_with_forms': after,
                                'independent_classes': expected_dimension})
        assert all(len(mon) >= 2 for mon in formal(expression_map[4, 5]))
        quadruples = list(combinations(range(6), 4))
        matching = []
        triples = list(combinations(range(1, 6), 3))
        old_indices = [24, 25, 39, 72, 107, 108, 168, 242, 243, 473]
        factors = [-1, -1, 1, -1, -4, -1, -2, -4, -1, -4]
        substitution = dict(zip(six_symbols, six_expressions))
        for triple, relation_index, factor in zip(triples, old_indices, factors):
            expression = six_relations[quadruples.index((0,)+triple)]
            polynomial = formal(expression.subs(substitution, simultaneous=True))
            assert polynomial == {m: factor*c for m, c in parsed[relation_index].items()}
            matching.append({'triple': triple, 'minimal_relation_index': relation_index,
                             'factor': factor, 'weight': minimal[relation_index]['weight']})
        result['six_column_embedding'] = {
            'source_formula_matches': 15, 'new_generator_expressions': {
                str(ij): str(expression_map[ij]) for ij in pairs if ij[1] == 5},
            'new_indecomposable_checks': new_classes,
            'p45_decomposable_in_full_R': True,
            'independent_generator_classes_in_full_R': 14,
            'ten_low_minimal_relation_matches': matching,
            'remaining_five_pfaffians':
                'The original weight48 Pfaffian was verified above; minimality of the other four is not asserted.'}
    return result

def pfaffian4(matrix, indices):
 i,j,k,l=indices
 return sp.expand(matrix[i,j]*matrix[k,l]-matrix[i,k]*matrix[j,l]+matrix[i,l]*matrix[j,k])

def verify_six_columns(a, b, c, q, v, deriv):
    """The sixth column, complete Pluecker presentation, and Koszul tail.

    The source-image dimension and straightening checks prove the subring
    presentation.  Minimality in the full E14 presentation is a separate
    bounded-input check below; the fifth new minor is decomposable there.
    """
    source = a+b+(c,)
    H = 28*a[1]*c**2-7*a[2]*b[7]+3*a[3]*b[6]-2*a[4]*b[5]+2*a[5]*b[4]
    qs = q+[560*c*H]
    vs = v+[-140*b[7]*H]
    assert all(deriv(f) == 0 for f in qs)
    assert all(sp.expand(deriv(f)+2*c*g) == 0 for f, g in zip(vs, qs))
    matrix = sp.Matrix([[0]+qs, [-1]+vs])
    pairs = list(combinations(range(6), 2))
    forms = [sp.expand(matrix[:, [i, j]].det()) for i, j in pairs]
    q_weights = [8, 10, 12, 12, 13]
    weights = [q_weights[j-1] if i == 0 else q_weights[i-1]+q_weights[j-1]+3
               for i, j in pairs]
    source_weights = [4]*6+[6]*8+[3]
    source_ell = [i-4 for i in range(6)]+[j-6 for j in range(8)]+[1]
    for f, weight in zip(forms, weights):
        assert deriv(f) == 0
        for exponent in sp.Poly(f, *source).monoms():
            assert sum(e*w for e, w in zip(exponent, source_weights)) == weight
            assert sum(e*h for e, h in zip(exponent, source_ell)) == 0
    symbols = sp.symbols(' '.join(f'P{i}{j}' for i, j in pairs))
    alternating = sp.zeros(6)
    for (i, j), symbol in zip(pairs, symbols):
        alternating[i, j] = symbol
        alternating[j, i] = -symbol
    quadruples = list(combinations(range(6), 4))
    relations = [pfaffian4(alternating, indices) for indices in quadruples]
    relation_weights = []
    for relation in relations:
        degrees = {sum(e*w for e, w in zip(exponent, weights))
                   for exponent in sp.Poly(relation, *symbols).monoms()}
        assert len(degrees) == 1
        relation_weights.append(degrees.pop())
        assert sp.expand(relation.subs(dict(zip(symbols, forms)), simultaneous=True)) == 0

    # The same standard-tableau straightening works with six columns.
    auxiliary_weights = [(j-i)**2 for i, j in pairs]
    order = lambda mon: (sum(e*w for e, w in zip(mon, auxiliary_weights)), mon)
    basis = sp.groebner(relations, *symbols, order=order, domain=sp.QQ)
    leading = {tuple(f.LM(order=order).exponents) for f in basis.polys}
    expected = set()
    for i, j, k, l in quadruples:
        exponent = [0]*len(pairs)
        exponent[pairs.index((i, l))] += 1
        exponent[pairs.index((j, k))] += 1
        expected.add(tuple(exponent))
    assert len(basis.polys) == 15 and leading == expected

    source_columns = [a[1], a[2], a[3], a[4], a[5], b[3], b[4], b[5], b[6]]
    chart_pairs = [(0, i) for i in range(1, 6)]+[(1, i) for i in range(2, 6)]
    chart_forms = [forms[pairs.index(ij)] for ij in chart_pairs]
    point = dict(zip(source, range(1, 16)))
    jacobian = sp.Matrix(chart_forms).jacobian(source_columns).subs(point).det()
    assert jacobian == -5454675280480275293875200000000000000000000000

    # E_(ijk) denotes a free-module basis vector for R_(0ijk), not the
    # polynomial R_(0ijk) itself.  This distinction makes the second
    # identity an actual relation between first syzygies.
    triples = list(combinations(range(1, 6), 3))
    four_sets = list(combinations(range(1, 6), 4))
    e_symbols = sp.symbols(' '.join('E'+''.join(map(str, I)) for I in triples))
    e = dict(zip(triples, e_symbols))
    formal_q = [alternating[0, i] for i in range(1, 6)]
    first_syzygies = {}
    first_weights = []
    for indices in four_sets:
        first_syzygies[indices] = sp.expand(sum(
            (-1)**position*formal_q[i-1]*e[indices[:position]+indices[position+1:]]
            for position, i in enumerate(indices)))
        first_weights.append(sum(q_weights[i-1] for i in indices)+3)
    e_to_relations = {e[I]: relations[quadruples.index((0,)+I)] for I in triples}
    assert all(sp.expand(syzygy.subs(e_to_relations, simultaneous=True)) == 0
               for syzygy in first_syzygies.values())
    all_indices = tuple(range(1, 6))
    second = sum((-1)**position*formal_q[i-1]
                 *first_syzygies[all_indices[:position]+all_indices[position+1:]]
                 for position, i in enumerate(all_indices))
    assert sp.expand(second) == 0
    assert first_weights == [45, 46, 46, 48, 50]
    result = {
        'source_D_and_gradings': True,
        'column_q5': str(qs[4]), 'column_v5': str(vs[4]),
        'generator_pairs': pairs, 'generator_weights': weights,
        'relation_quadruples': quadruples, 'relation_weights': relation_weights,
        'source_pluecker_identities': 15, 'groebner_basis_size': len(basis.polys),
        'standard_tableau_leading_terms': True,
        'dimension': 9, 'jacobian_minor': str(jacobian),
        'jacobian_source_columns': list(map(str, source_columns)),
        'jacobian_point': list(range(1, 16)),
        'first_syzygy_quadruples': four_sets,
        'first_syzygy_weights': first_weights,
        'koszul_second_syzygy_weight': sum(q_weights)+3,
        'koszul_second_syzygy_as_free_module_identity': True,
        'global_minimality_scope':
            'The source and formal identities above do not by themselves prove global minimality; '
            'the bounded presentation and first/second syzygy ranks are separate checks.'}
    return result, (forms, symbols, relations)

def main():
 parser=argparse.ArgumentParser(description=__doc__)
 parser.add_argument('--invariants',type=Path,help='Preverified compute_invariants.py --max-weight 40 JSON.')
 args=parser.parse_args()
 a=sp.symbols('a0:6');b=sp.symbols('b0:8');c=sp.Symbol('c');src=a+b+(c,)
 q=[2*a[4]**2-5*a[3]*a[5],
    -56*a[2]*c**2+21*a[3]*b[7]-12*a[4]*b[6]+10*a[5]*b[5],
    4*(56*b[4]*c**2-35*b[5]*b[7]+15*b[6]**2),
    25*a[2]*a[5]**2-15*a[3]*a[4]*a[5]+4*a[4]**3]
 v=[c*(5*a[2]*a[5]-a[3]*a[4]),
    2*c*(7*a[2]*b[7]-6*a[3]*b[6]+6*a[4]*b[5]-8*a[5]*b[4]),
    -4*c*(70*b[3]*c**2-21*b[4]*b[7]+5*b[5]*b[6]),
    -2*c*(5*a[2]*a[4]*a[5]-5*a[3]**2*a[5]+a[3]*a[4]**2)]
 def deriv(f):
  return sp.expand(sum((i+1)*a[i+1]*sp.diff(f,a[i]) for i in range(5))+
   sum((j+1)*b[j+1]*sp.diff(f,b[j]) for j in range(7))+8*c**2*sp.diff(f,b[7]))
 assert all(deriv(f)==0 for f in q)
 assert all(sp.expand(deriv(f)+2*c*g)==0 for f,g in zip(v,q))
 matrix=sp.Matrix([[0]+q,[-1]+v])
 pairs=list(combinations(range(5),2))
 forms=[sp.expand(matrix[:,[i,j]].det()) for i,j in pairs]
 weights=[8,10,12,12,21,23,23,25,25,27]
 source_weights=[4]*6+[6]*8+[3]
 source_ell=[i-4 for i in range(6)]+[j-6 for j in range(8)]+[1]
 for f,w in zip(forms,weights):
  assert deriv(f)==0
  for e in sp.Poly(f,*src).monoms():
   assert sum(i*j for i,j in zip(e,source_weights))==w
   assert sum(i*j for i,j in zip(e,source_ell))==0
 p=sp.symbols('p01 p02 p03 p04 p12 p13 p14 p23 p24 p34')
 alt=sp.zeros(5)
 for (i,j),z in zip(pairs,p):alt[i,j]=z;alt[j,i]=-z
 rels=[pfaffian4(alt,I) for I in combinations(range(5),4)]
 relation_weights=[]
 for rel in rels:
  ws={sum(i*j for i,j in zip(e,weights)) for e in sp.Poly(rel,*p).monoms()}
  assert len(ws)==1;relation_weights.append(ws.pop())
  assert sp.expand(rel.subs(dict(zip(p,forms)),simultaneous=True))==0
 # Straightening order: p_il p_jk exceeds both other terms when i<j<k<l.
 auxiliary_weights=[(j-i)**2 for i,j in pairs]
 order=lambda m:(sum(e*w for e,w in zip(m,auxiliary_weights)),m)
 gb=sp.groebner(rels,*p,order=order,domain=sp.QQ)
 leading=[tuple(f.LM(order=order).exponents) for f in gb.polys]
 expected=[]
 for i,j,k,l in combinations(range(5),4):
  e=[0]*10;e[pairs.index((i,l))]+=1;e[pairs.index((j,k))]+=1;expected.append(tuple(e))
 assert len(gb.polys)==5 and set(leading)==set(expected)
 # Exact weighted Hilbert series from the leading monomial ideal.
 t=sp.Symbol('t');num=sp.Integer(0)
 for mask in range(1<<len(leading)):
  exponent=[0]*10
  for j,m in enumerate(leading):
   if mask&(1<<j):exponent=[max(e,f) for e,f in zip(exponent,m)]
  num+=(-1)**mask.bit_count()*t**sum(e*w for e,w in zip(exponent,weights))
 expected_num=1-2*t**33-t**35-t**37-t**48+t**45+t**56+t**58+2*t**60-t**93
 assert sp.expand(num-expected_num)==0
 # A single exact nonzero 7x7 Jacobian minor proves source-image dimension >=7.
 chosen_source=[a[2],a[3],a[4],a[5],b[3],b[4],b[5]]
 point=dict(zip(src,range(1,16)))
 jacobian=sp.Matrix(forms[:7]).jacobian(chosen_source).subs(point).det()
 assert jacobian==-2953221209228304000000000000000
 # The first Pfaffian syzygy has weight45. The fifth relation has weight48.
 R0123,R0124,R0134,R0234,R1234=rels
 syzygy=p[3]*R0123-p[2]*R0124+p[1]*R0134-p[0]*R0234
 assert sp.expand(syzygy)==0
 result={'status':'PASS','field':'QQ','source_D_and_gradings':True,
  'generator_weights':weights,'relation_weights':relation_weights,
  'groebner_basis_size':len(gb.polys),'jacobian_minor':str(jacobian),
  'jacobian_source_columns':list(map(str,chosen_source)),
  'hilbert_numerator':str(expected_num),'first_pfaffian_syzygy_weight':45}
 six_result, extended=verify_six_columns(a,b,c,q,v,deriv)
 result['six_column_plucker']=six_result
 if args.invariants:
  result['bounded_presentation']=verify_input(args.invariants,src,forms,p,rels,extended)
 print(json.dumps(result,indent=2))

if __name__=='__main__':main()
