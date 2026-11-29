#!/usr/bin/env python3
"""Exact R7-module relations for the explicit generators of C_h.

All coefficient spaces are actual QQ bases of R7, not free polynomial-ring
monomials modulo an unchecked relation truncation. Lower relation products are
reduced back to these bases before computing minimal module relations.
The calculation certifies all degrees through --max-weight (coefficient
weights). For C_1 through weight 56, global completeness additionally uses the
manuscript's independent theorem that its relation module is generated there.
All generated JSON is reproducible and should not be committed.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
import gzip
import hashlib
import json
from pathlib import Path
import resource
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
from verify_e7_generators import Echelon, poly_mul, subtract_multiple, expected_bigraded, sym_char
from compute_e7_relations import FormalSpan, primitive_integer_relation
from verify_e7_discriminant import determinant


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--h', type=int, default=1)
    parser.add_argument('--max-weight', type=int, default=56)
    parser.add_argument('--generators', type=Path, default=ROOT / 'build/e7/minimal-generators.json')
    parser.add_argument('--output', type=Path)
    parser.add_argument('--include-kernel-bases', action='store_true',
                        help='Also serialize nonminimal kernel-basis rows; every row is verified regardless.')
    args = parser.parse_args()
    h, bound = args.h, args.max_weight
    if h < 1 or bound < 4*h+14 or bound % 2:
        parser.error('--h must be positive and --max-weight even and at least 4*h+14')
    if not args.generators.exists():
        parser.error('Missing generator input. Run python scripts/verify_e7_generators.py first.')
    default_name = ('semicharacter-minimal-relations.json'
                    if h == 1 and bound == 56 and not args.include_kernel_bases
                    else f'c{h}-module-relations-w{bound}.json.gz')
    output = args.output or ROOT / 'build/e7' / default_name
    started = time.time()
    cert_bytes = args.generators.read_bytes()
    cert = json.loads(cert_bytes)
    gs = cert['selected_generators']
    assert len(gs) == 69
    source_bytes = (ROOT / 'certificates/inputs/generators.json.gz').read_bytes()
    source_hash = hashlib.sha256(source_bytes).hexdigest()
    manifest = json.loads((ROOT / 'certificates/manifest.json').read_text())
    binding = next(a for a in manifest['artifacts'] if a['archive']=='inputs/generators.json.gz')
    assert source_hash == cert['source_gzip_sha256'] == binding['compressed_sha256']
    source = json.loads(gzip.decompress(source_bytes))
    assert source['variables'] == [f'f{i}' for i in range(6)] + [f'g{i}' for i in range(8)] + ['c']
    original = {g['name']: g for g in source['generators']}
    for g in gs:
        assert {tuple(e): c for c, e in g['terms']} == {
            tuple(e[:-1]): c for c, e in original[g['source_name']]['terms'] if e[-1] == 0}
        assert original[g['source_name']]['weight'] == g['weight']
        assert all((sum(e[:6]), sum(e[6:])) == tuple(g['bidegree']) for c, e in g['terms'])
        assert all(4*sum(e[:6])+6*sum(e[6:]) == g['weight'] for c, e in g['terms'])
        assert all(sum((i-4)*e[i] for i in range(6))
                   + sum((i-6)*e[6+i] for i in range(8)) == 0 for c, e in g['terms'])

    bits = max(4, (bound // 4).bit_length())
    def pack(e):
        return sum(x << (bits*i) for i, x in enumerate(e))
    def monomial(powers):
        e = [0]*14
        for i, exponent in powers.items():
            e[i] += exponent
        assert min(e) >= 0
        return pack(e)

    gpolys = [{pack(e): c for c, e in g['terms']} for g in gs]
    gweights = [g['weight'] for g in gs]
    gbidegrees = [tuple(g['bidegree']) for g in gs]
    gnames = [g['source_name'] for g in gs]
    assert gnames == cert['selected_source_names'] and len(set(gnames)) == 69
    gindex = {name: i for i, name in enumerate(gnames)}

    module = []
    for j in range(h+1):
        module.append({'name': f'P{j}', 'weight': 4*h+2*j, 'bidegree': (h-j, j),
                       'polynomial': {monomial({5:h-j, 13:j}): 1}})
    for j in range(h):
        module.append({'name': f'Q{j}', 'weight': 4*h+6+2*j, 'bidegree': (h-j, j+1),
                       'polynomial': {monomial({4:1, 5:h-1-j, 13:j+1}): 7,
                                      monomial({5:h-j, 12:1, 13:j}): -5}})

    @lru_cache(None)
    def evaluate_word(word):
        return {0:1} if not word else poly_mul(evaluate_word(word[:-1]), gpolys[word[-1]])
    @lru_cache(None)
    def check_word(word):
        return {0:1} if not word else poly_mul(gpolys[word[0]], check_word(word[1:]))

    coefficient_bound = bound - 4*h
    words = [[] for _ in range(coefficient_bound+1)]
    words[0] = [()]
    word_degree = {(): (0,0)}
    for i, (weight, (a,b)) in enumerate(zip(gweights, gbidegrees)):
        for k in range(weight, coefficient_bound+1):
            for word in words[k-weight]:
                new = word+(i,)
                words[k].append(new)
                c,d = word_degree[word]
                word_degree[new] = (a+c,b+d)
    ring_spaces = {}
    ring_by_weight = defaultdict(list)
    ring_basis_checks = []
    for k in range(0,coefficient_bound+1,2):
        by_degree = defaultdict(list)
        for word in sorted(words[k]):
            by_degree[word_degree[word]].append(word)
        for b in range(k//6+1):
            if (k-6*b)%4:
                continue
            a = (k-6*b)//4
            space = Echelon()
            for word in by_degree[a,b]:
                space.insert(evaluate_word(word),word)
            assert len(space.rows) == expected_bigraded(a,b)
            ring_basis_checks.append({'weight':k,'bidegree':[a,b],
                                      'source_word_count':len(by_degree[a,b]),
                                      'rank_QQ':len(space.rows),'character_dimension':expected_bigraded(a,b)})
            if space.rows:
                ring_spaces[a,b] = space
                ring_by_weight[k].append(((a,b),space.original))

    @lru_cache(None)
    def multiply_coefficient(gi, word):
        a,b = gbidegrees[gi]
        c,d = word_degree[word]
        space = ring_spaces[a+c,b+d]
        p = {m: Fraction(x) for m,x in poly_mul(gpolys[gi],evaluate_word(word)).items()}
        result = {}
        while p:
            pivot = min(p)
            assert pivot in space.rows
            row, expression = space.rows[pivot]
            factor = p[pivot]
            subtract_multiple(p,row,factor)
            subtract_multiple(result,expression,-factor)
        return result

    def multiply_relation(gi, relation):
        result = {}
        for (mi,word),coefficient in relation.items():
            for new_word,c in multiply_coefficient(gi,word).items():
                key = (mi,new_word)
                result[key] = result.get(key,0)+coefficient*c
        return {key:c for key,c in result.items() if c}

    def module_dimension(a,b):
        if min(a,b) < 0 or a+b<h:
            return 0
        f,g = sym_char(5,a),sym_char(7,b)
        highest = 3*a+5*b+2*h
        return sum(c*(g.get(highest-w,0)-g.get(highest+2-w,0)) for w,c in f.items())

    def verify_relation(relation):
        total = {}
        for (mi,word),coefficient in relation.items():
            product = poly_mul(module[mi]['polynomial'],check_word(word))
            subtract_multiple(total,product,-coefficient)
        assert not total

    def encode(relation):
        return [{'coefficient': int(c), 'module_generator': module[mi]['name'],
                 'ring_monomial': [gnames[i] for i in word]}
                for (mi,word),c in sorted(relation.items())]

    # This uniform family is an exact source identity for every j, including
    # weights above the finite minimality calculation below.
    first_family = []
    for j in range(h):
        relation = {(j,(gindex['F14_1'],)):-20,
                    (j,(gindex['F14_2'],)):5,
                    (j+1,(gindex['F12_2'],)):7,
                    (h+1+j,(gindex['F8_1'],)):-2}
        verify_relation(relation)
        first_family.append({'weight':4*h+14+2*j,'relation':encode(relation)})

    kernels = {}
    records = []
    output_relations = []
    minimal_vectors = defaultdict(list)
    checks = 0
    total_minimal = 0
    for k in range(4*h,bound+1,2):
        candidates = defaultdict(list)
        for mi,m in enumerate(module):
            for (a,b),basis in ring_by_weight.get(k-m['weight'],[]):
                c,d = m['bidegree']
                for p,word in basis:
                    candidates[a+c,b+d].append(((mi,word),poly_mul(m['polynomial'],p)))
        block_records = []
        for b in range(k//6+1):
            if (k-6*b)%4:
                continue
            a = (k-6*b)//4
            expected = module_dimension(a,b)
            columns = sorted(candidates[a,b])
            if not columns and not expected:
                continue
            space = Echelon()
            basis = []
            for key,p in columns:
                independent,relation = space.insert(p,key)
                if not independent:
                    assert relation[key] == 1
                    basis.append(primitive_integer_relation(relation))
            assert len(space.rows) == expected
            assert len(basis) == len(columns)-expected
            whole = FormalSpan()
            for relation in basis:
                assert whole.insert(relation)
            lower = FormalSpan()
            product_count = 0
            for gi,(c,d) in enumerate(gbidegrees):
                if c>a or d>b:
                    continue
                for relation in kernels.get((a-c,b-d),[]):
                    product = multiply_relation(gi,relation)
                    assert not whole.reduce(product)
                    lower.insert(product)
                    product_count += 1
            lower_rank = len(lower.rows)
            minimal_count = 0
            for j,relation in enumerate(basis,1):
                minimal = lower.insert(relation)
                minimal_count += minimal
                verify_relation(relation)
                checks += 1
                identifier = f'C{h}_R{k}_{a}_{b}_{j}'
                if minimal:
                    minimal_vectors[k].append((identifier,relation))
                if minimal or args.include_kernel_bases:
                    output_relations.append({'id':identifier,'weight':k,'bidegree':[a,b],
                                             'minimal':minimal,'relation':encode(relation)})
            assert len(lower.rows) == len(basis)
            assert minimal_count == len(basis)-lower_rank
            kernels[a,b] = basis
            block_records.append({'bidegree':[a,b],'free_module_dimension':len(columns),
                                  'evaluation_rank_QQ':expected,'kernel_dimension':len(basis),
                                  'lower_relation_products':product_count,'lower_product_rank_QQ':lower_rank,
                                  'minimal_relation_count':minimal_count})
        record = {'weight':k,
                  **{key:sum(r[key] for r in block_records)
                     for key in ('free_module_dimension','evaluation_rank_QQ','kernel_dimension',
                                 'lower_product_rank_QQ','minimal_relation_count')},
                  'bigraded':block_records}
        records.append(record)
        total_minimal += record['minimal_relation_count']
        print(json.dumps({key:value for key,value in record.items() if key!='bigraded'})
              +f' elapsed={time.time()-started:.3f}s',flush=True)

    first = next(r for r in records if r['kernel_dimension'])
    assert first['weight'] == 4*h+14 and first['kernel_dimension'] == 1

    # The linear coefficient classes live in (R_+/R_+^2) times the free module.
    # For C1 the 116 independent classes give a separate minimality certificate.
    linear_certificates = []
    linear_rank = 0
    for weight, entries in sorted(minimal_vectors.items()):
        span = FormalSpan()
        independent_rows = []
        independent_ids = []
        for identifier, relation in entries:
            linear = {(mi,word[0]):c for (mi,word),c in relation.items() if len(word)==1}
            if span.insert(linear):
                independent_rows.append(linear)
                independent_ids.append(identifier)
        pivots = sorted(span.rows)
        minor = determinant([[row.get(pivot,0) for pivot in pivots] for row in independent_rows])
        assert minor != 0
        linear_rank += len(pivots)
        linear_certificates.append({
            'weight':weight,'rank_QQ':len(pivots),'relation_ids':independent_ids,
            'columns':[{'module_generator':module[mi]['name'],'ring_generator':gnames[gi]}
                       for mi,gi in pivots],
            'integer_minor':minor,
        })
    if h == 1:
        assert linear_rank == total_minimal
        expected_distribution = dict(zip(range(18,57,2),[1,2,3,5,7,8,9,11,9,10,10,8,8,7,6,4,4,2,1,1]))
        assert {r['weight']:r['minimal_relation_count'] for r in records if r['minimal_relation_count']} == {
            k:v for k,v in expected_distribution.items() if k<=bound}

    result = {'date':'2026-11-29','h':h,'maximum_coefficient_weight':bound,
              'scope':'Exact R7-module kernels and minimal relation classes through the stated bound. All-weight completeness for C1 when the bound is at least 56 uses the manuscript stopping theorem, not extrapolation from this calculation.',
              'global_completion_input':('C1 relations are generated in weights <=56 by the independent conductor/lifting presentation theorem.' if h==1 and bound>=56 else None),
              'source_gzip_sha256':source_hash,
              'ring_generators_sha256':hashlib.sha256(cert_bytes).hexdigest(),
              'ring_generator_source_names':gnames,
              'ring_coefficient_basis_checks':ring_basis_checks,
              'module_generators':[{key:value for key,value in m.items() if key!='polynomial'} for m in module],
              'minimal_relation_count_through_bound':total_minimal,'identity_checks':checks,
              'linear_part_rank_QQ':linear_rank,'linear_part_integer_minors':linear_certificates,
              'determinant_pair_products_expanded':False,
              'uniform_first_relation_family':first_family,'records':records,'relations':output_relations}
    if h == 1 and bound >= 56:
        distribution = Counter()
        for weight, entries in minimal_vectors.items():
            for j in range(28):
                distribution[weight+191+2*j] += len(entries)
        assert sum(distribution.values()) == 3248 and max(distribution) == 301
        result['determinant_module_presentation_from_shift_theorem'] = {
            'minimal_generators':57,'minimal_relations':3248,
            'minimum_relation_weight':min(distribution),'maximum_relation_weight':max(distribution),
            'relation_weight_distribution':dict(sorted(distribution.items())),
            'construction':'For each C1 relation A*P0+B*P1+C*Q0 and each j=0,...,27, use A*Pj+B*P(j+1)+C*Qj on the determinant generators xi*Pj, xi*Qj.',
            'dependency':'The manuscript direct-sum theorem K_h=direct_sum_j K_1(-4(h-1)-2j). The 3248 lifted rows are not recomputed individually here.',
        }
    data=(json.dumps(result,ensure_ascii=False,indent=2)+'\n').encode()
    output.parent.mkdir(parents=True,exist_ok=True)
    output.write_bytes(gzip.compress(data,mtime=0) if output.suffix=='.gz' else data)
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    if sys.platform == 'darwin':
        rss /= 1024
    print(json.dumps({'output':str(output),'minimum_relation_weight':first['weight'],
                      'minimal_relations_through_bound':total_minimal,'identities_checked':checks,
                      'linear_part_rank_QQ':linear_rank,
                      'output_bytes':output.stat().st_size,'elapsed':time.time()-started,
                      'max_rss_kib':rss},indent=2))


if __name__=='__main__':
    main()
