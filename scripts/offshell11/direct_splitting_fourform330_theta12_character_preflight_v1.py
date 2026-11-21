#!/usr/bin/env python3
"""Exact Spin9 character dimensions for the next theta12 strict first-lift gate."""
import hashlib
import itertools
import json
import sys
from collections import defaultdict
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_higher_character as prior
import direct_splitting_fourform330_scalar_gate as scalar

OUT = ROOT / 'results/direct_splitting_fourform330_d1_20261031/theta12_character_preflight_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def convolution(left, right):
    out = defaultdict(int)
    for a, count_a in left.items():
        for b, count_b in right.items():
            out[tuple(a[i] + b[i] for i in range(4))] += count_a * count_b
    return out


def main():
    weights = list(itertools.product((-1, 1), repeat=4))
    half = [{(0, 0, 0, 0): 1}] + [{} for _ in range(16)]
    for weight in weights:
        for degree in range(16, 0, -1):
            for old, count in list(half[degree - 1].items()):
                new = tuple(old[i] + weight[i] for i in range(4))
                half[degree][new] = half[degree].get(new, 0) + count
    rho, weyl = prior.weyl_signed_rho()
    def mult(character, highest):
        return prior.multiplicity(character, rho, weyl, highest)
    def graded(degree, kind):
        rows = []
        for radical in range(degree + 1):
            if radical > 16 or degree - radical > 16:
                rows.append({'radical_degree': radical, 'total': 0})
                continue
            character = convolution(half[radical], half[degree-radical])
            if kind == 'source':
                counts = {key: mult(character, weight)
                          for key, weight in prior.TARGETS.items()}
                total = counts['36'] + 2 * counts['84'] + counts['126']
            elif kind == 'target':
                counts = {'16': mult(character, (1, 1, 1, 1)),
                          '128': mult(character, (3, 1, 1, 1))}
                total = 4 * counts['16'] + 2 * counts['128']
            else:
                counts = {'singlets': mult(character, (0, 0, 0, 0))}
                total = counts['singlets']
            rows.append({'radical_degree': radical, **counts, 'total': total})
        return rows
    result = {'theta10_scalar_target': graded(10, 'scalar'),
              'theta11_symbol_target': graded(11, 'target'),
              'theta12_leading_source': graded(12, 'source'),
              'theta13_first_lift_target': graded(13, 'target'),
              'theta14_correction_source': graded(14, 'source')}
    totals = {key: sum(row['total'] for row in rows) for key, rows in result.items()}
    if totals != {'theta10_scalar_target': 17,
                  'theta11_symbol_target': 1200,
                  'theta12_leading_source': 1065,
                  'theta13_first_lift_target': 1852,
                  'theta14_correction_source': 1585}:
        raise AssertionError(('character totals', totals))
    if len(weyl) != 384:
        raise AssertionError('B4 Weyl group')
    g,c,h=scalar.frame()
    gamma=[g[1]+g[6],g[1]-g[6]]+h
    blocks=Counter()
    for form in itertools.combinations(range(11),4):
        matrix=c.copy()
        for a in form:
            matrix=matrix@gamma[a]
        for r in range(32):
            for s in range(r+1,32):
                if matrix[r,s]:
                    blocks[int(r<16)+int(s<16)]+=1
    if blocks != {0:1344,1:2592,2:1344}:
        raise AssertionError(('gamma-four radical block support',blocks))
    low={'j1_scalar_possible_theta12_source_k1_to3':
             sum(result['theta12_leading_source'][k]['total'] for k in (1,2,3)),
         'j0_to3_symbol_possible_theta12_source_k0_to4':
             sum(result['theta12_leading_source'][k]['total'] for k in range(5)),
         'j0_to3_symbol_target':
             sum(result['theta11_symbol_target'][j]['total'] for j in range(4)),
         'j1_to3_first_lift_target':
             sum(result['theta13_first_lift_target'][j]['total'] for j in (1,2,3)),
         'j1_to3_reachable_theta14_correction_k1_to4':
             sum(result['theta14_correction_source'][k]['total'] for k in (1,2,3,4))}
    if low != {'j1_scalar_possible_theta12_source_k1_to3':119,
               'j0_to3_symbol_possible_theta12_source_k0_to4':249,
               'j0_to3_symbol_target':196,
               'j1_to3_first_lift_target':152,
               'j1_to3_reachable_theta14_correction_k1_to4':208}:
        raise AssertionError(('low-grade capacity',low))
    report = {'schema': 'direct-splitting-fourform330-theta12-character-preflight-v1',
              'passed': True, 'radical_graded_counts': result, 'totals': totals,
              'spin9_weyl_order': len(weyl),
              'gamma_four_nonzero_spinor_pairs_by_removed_radical_count':
                  {str(k):v for k,v in sorted(blocks.items())},
              'j1_low_grade_capacity':low,
              'bindings': {str(prior.OUT.relative_to(ROOT)): sha(prior.OUT)},
              'boundary': 'Exact character inventory only, not a source kernel, operator rank, lift, or no-scalar result. Theta12 first lift requires actual 1065-source, 1585-correction and 1852-target maps unless a proven support or regularity reduction applies.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'totals': totals}))


if __name__ == '__main__':
    main()
