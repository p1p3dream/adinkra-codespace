#!/usr/bin/env python3
"""Audit complete active-factor blocks against archived degree-specific maps."""

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
FULL = BASE / 'coupled_vector_320_full_active_factor_blocks_v1.json'
EVEN = BASE / 'coupled_vector_320_full_active_even_blocks_v1.json'
ODD = BASE / 'coupled_vector_320_full_active_odd_blocks_v1.json'
OLDER = [BASE / name for name in (
    'coupled_vector_320_fk_degree2_factor_block_v1.json',
    'coupled_vector_320_fk_degree3_factor_block_v1.json',
    'coupled_vector_320_fk_degree4_factor_block_v1.json',
    'coupled_vector_320_fk_degree5_new_factor_block_v1.json',
    'coupled_vector_320_fk_n1_highest_block_v2.json')]
OUT = BASE / 'coupled_vector_320_full_active_factor_audit_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert json.loads(FULL.read_text())['passed']
    even = {tuple(x['weight_doubled']): x for x in json.loads(EVEN.read_text())['blocks']}
    odd = {tuple(x['weight_doubled']): x for x in json.loads(ODD.read_text())['blocks']}
    assert len(even) == 16 and len(odd) == 8
    comparisons = 0
    for path in OLDER[:4]:
        old = json.loads(path.read_text())
        lookup = even if 'degree2_' in path.name or 'degree4_' in path.name else odd
        for block in old['blocks']:
            current = lookup[tuple(block['weight_doubled'])]
            assert current['coefficient_numerators'] == block['coefficient_numerators']
            assert current['coefficient_denominator'] == block['coefficient_denominator']
            assert current['exact_coefficient_rank'] == block['exact_coefficient_rank']
            comparisons += 1
    old = json.loads(OLDER[4].read_text())
    current = odd[(1, 1, 1, 1)]
    assert current['coefficient_numerators'] == old['coefficient_numerators']
    assert current['coefficient_denominator'] == old['rational_coefficient_denominator']
    comparisons += 1
    assert comparisons == 13
    report = {
        'schema': 'coupled-vector-320-full-active-factor-audit-v1',
        'passed': True,
        'complete_equal_weight_factor_blocks': 24,
        'archived_coefficient_blocks_identical': comparisons,
        'all_full_target_inclusion_residuals_zero': True,
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                         (FULL, EVEN, ODD, *OLDER, Path(__file__))},
        'boundary': 'Complete special-fibre active factor maps only. Radical off-diagonal scalar maps and integral DVR readouts are not supplied.'
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'comparisons': comparisons}))


if __name__ == '__main__':
    main()
