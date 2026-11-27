#!/usr/bin/env python3
"""Exact Hilbert arithmetic for the non-CM odd quotient criterion.

The mathematical input is odd:parameter-koszul and
odd:source-quotient-high-degree in papers/sections/odd_quotients.tex.
This script does not prove these local-cohomology or source-comparison
theorems or the graded deficiency splitting in canonical.tex.  It checks
their finite degree arithmetic using two independent
integer character constructions and the existing rational Hilbert series.

No prior computation output or coefficient JSON is required.
"""

import argparse
from collections import Counter
from functools import lru_cache
from itertools import combinations
import json
from math import comb
from pathlib import Path

from verify_hilbert_rational import rational_coefficients


SEVEN_BIDEGREES = ((2, 0), (1, 1), (3, 0), (0, 2),
                  (2, 1), (1, 2), (1, 3))
SEVEN_WEIGHTS = tuple(4*d+6*e for d, e in SEVEN_BIDEGREES)
ELEVEN_WEIGHTS = SEVEN_WEIGHTS + (18, 30, 36, 48)


@lru_cache(None)
def rectangle(d, width):
    if d == 0 or width == 0:
        return (1,)
    result = [0]*(d*width+1)
    for i, value in enumerate(rectangle(d, width-1)):
        result[i] += value
    for i, value in enumerate(rectangle(d-1, width)):
        result[i+width] += value
    return tuple(result)


def independent_characters(max_degree, width):
    """Unbounded monomial counting, one variable weight at a time."""
    rows = [[0]*(width*max_degree+1) for _ in range(max_degree+1)]
    rows[0][0] = 1
    for weight in range(width+1):
        for degree in range(1, max_degree+1):
            for index in range(weight, width*degree+1):
                rows[degree][index] += rows[degree-1][index-weight]
    for degree, row in enumerate(rows):
        assert sum(row) == comb(degree+width, width)
        assert tuple(row[:degree*width+1]) == rectangle(degree, width)
    return rows


@lru_cache(None)
def odd_bigraded_dimension(d, e):
    """Dimension of (ker D)_(d,e,ell=-1), before the c shift."""
    if d < 0 or e < 0 or d == e == 0:
        return 0
    left, right = rectangle(d, 5), rectangle(e, 8)
    target = d+2*e+1

    def coefficient(index):
        return right[index] if 0 <= index < len(right) else 0

    value = sum(x*(coefficient(target-i)-coefficient(target-1-i))
                for i, x in enumerate(left))
    assert value >= 0, (d, e, value)
    return value


def bigraded_factors():
    euler, correction, torsion = Counter(), Counter(), Counter()
    for size in range(8):
        for indices in combinations(range(7), size):
            degree = tuple(sum(SEVEN_BIDEGREES[i][j] for i in indices)
                           for j in range(2))
            euler[degree] += (-1)**size
            if size == 2:
                torsion[degree] += 1
            if size >= 3:
                correction[degree] += (-1)**(size-3)
    return euler, correction, torsion


def odd_quotient_coefficients(weights, max_weight=135):
    result = [value if k % 2 else 0
              for k, value in enumerate(rational_coefficients(max_weight))]
    for weight in weights:
        result = [value-(result[k-weight] if k >= weight else 0)
                  for k, value in enumerate(result)]
    for size in range(3, len(weights)+1):
        for entries in combinations(weights, size):
            k = 3+sum(entries)
            if k <= max_weight:
                result[k] += (-1)**(size-3)
    assert min(result) >= 0
    return result


def verify():
    independent_characters(33, 5)
    independent_characters(22, 8)
    rational = rational_coefficients(135)
    for k in range(1, 136, 2):
        value = sum(odd_bigraded_dimension(d, e)
                    for d in range(34) for e in range(23)
                    if 4*d+6*e+3 == k)
        assert value == rational[k], (k, value, rational[k])

    euler, correction, torsion = bigraded_factors()
    rows, all_rows = [], []
    for d in range(34):
        for e in range(23):
            k = 4*d+6*e+3
            if k > 135:
                continue
            naive = sum(value*odd_bigraded_dimension(d-a, e-b)
                        for (a, b), value in euler.items())
            quotient = naive+correction[d, e]
            assert quotient >= torsion[d, e] >= 0, (d, e, quotient)
            row = {'d': d, 'e': e, 'k': k,
                   'M': odd_bigraded_dimension(d, e),
                   'M_mod_seven': quotient,
                   'H0': torsion[d, e],
                   'Koszul_Euler_correction': correction[d, e]}
            all_rows.append(row)
            if d+e <= 28:
                rows.append(row)
    q7 = odd_quotient_coefficients(SEVEN_WEIGHTS)
    for k in range(136):
        assert sum(row['M_mod_seven'] for row in all_rows
                   if row['k'] == k) == q7[k]
    q11 = odd_quotient_coefficients(ELEVEN_WEIGHTS)
    unknown = [row for row in rows if row['k'] > 58]
    seven = {
        'weights': SEVEN_WEIGHTS,
        'admissible_bidegrees': len(rows),
        'nonzero_bidegrees': sum(row['M_mod_seven'] > 0 for row in rows),
        'full_M_dimension_sum': sum(row['M'] for row in rows),
        'quotient_dimension_sum': sum(row['M_mod_seven'] for row in rows),
        'already_known_through_58_dimension_sum': sum(
            row['M_mod_seven'] for row in rows if row['k'] <= 58),
        'remaining_bidegrees': len(unknown),
        'remaining_dimension_sum': sum(row['M_mod_seven'] for row in unknown),
        'largest_block': max(rows, key=lambda row: row['M_mod_seven']),
        'H0_length': sum(torsion.values()),
        'H0_max_weight': 3+sum(sorted(SEVEN_WEIGHTS)[-2:]),
        'source_cokernel_length': len(SEVEN_WEIGHTS),
        'source_cokernel_max_weight': 3+max(SEVEN_WEIGHTS),
        'all_weights_no_t_cut_dimension_sum': sum(q7),
        'all_weights_no_t_cut_max_dimension': max(q7),
        'rows': rows,
    }
    eleven_torsion = Counter(3+sum(pair)
                             for pair in combinations(ELEVEN_WEIGHTS, 2))
    eleven = {
        'weights': ELEVEN_WEIGHTS,
        'quotient_dimension_sum_through_135': sum(q11),
        'quotient_dimension_sum_59_through_135': sum(q11[59:]),
        'largest_dimension': max(q11),
        'largest_dimension_weight': q11.index(max(q11)),
        'H0_length': sum(eleven_torsion.values()),
        'H0_max_weight': max(eleven_torsion),
        'H0_length_above_58': sum(value for k, value in eleven_torsion.items()
                                 if k > 58),
        'source_cokernel_length': len(ELEVEN_WEIGHTS),
        'source_cokernel_max_weight': 3+max(ELEVEN_WEIGHTS),
        'coefficients': q11,
    }
    assert seven['admissible_bidegrees'] == 372
    assert seven['nonzero_bidegrees'] == 365
    assert seven['quotient_dimension_sum'] == 81514
    assert seven['already_known_through_58_dimension_sum'] == 1232
    assert seven['remaining_bidegrees'] == 297
    assert seven['remaining_dimension_sum'] == 80282
    assert seven['largest_block']['M_mod_seven'] == 2076
    assert (seven['H0_length'], seven['H0_max_weight']) == (21, 41)
    assert (seven['source_cokernel_length'],
            seven['source_cokernel_max_weight']) == (7, 25)
    assert (eleven['quotient_dimension_sum_through_135'],
            eleven['quotient_dimension_sum_59_through_135'],
            eleven['largest_dimension']) == (16487, 15516, 664)
    assert (eleven['H0_length'], eleven['H0_max_weight']) == (55, 87)
    parameter_defects = {}
    for index in (2, 12):
        ranks = {p: comb(13, p+index) for p in range(1, 14-index)}
        defect = sum((-1)**(p+1)*rank for p, rank in ranks.items())
        assert defect == comb(12, index)
        parameter_defects[index] = {
            'positive_Koszul_ranks': ranks,
            'length_minus_multiplicity': defect,
        }
    assert parameter_defects[2]['length_minus_multiplicity'] == 66
    assert parameter_defects[12]['length_minus_multiplicity'] == 1
    cover_ranks = {p: sum(entry['positive_Koszul_ranks'].get(p, 0)
                           for entry in parameter_defects.values())
                   for p in range(1, 12)}
    cover_defect = sum((-1)**(p+1)*rank for p, rank in cover_ranks.items())
    assert cover_defect == comb(12, 2)+comb(12, 12) == 67
    parameter_defects['determinant_cover'] = {
        'deficiency_internal_degrees': {2: 3, 12: 9},
        'positive_Koszul_ranks': cover_ranks,
        'length_minus_multiplicity': cover_defect,
        'Buchsbaum_proof_is_in_manuscript': True,
    }
    return {'independent_character_counts_verified': True,
            'odd_rational_Hilbert_coefficients_through_135_verified': True,
            'seven': seven, 'eleven': eleven,
            'full_parameter_defect_arithmetic': parameter_defects}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    result = verify()
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(result, ensure_ascii=False, indent=2)+'\n')
    summary = {**result, 'seven': {k: v for k, v in result['seven'].items()
                                 if k != 'rows'},
               'eleven': {k: v for k, v in result['eleven'].items()
                          if k != 'coefficients'}}
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == '__main__':
    main()
