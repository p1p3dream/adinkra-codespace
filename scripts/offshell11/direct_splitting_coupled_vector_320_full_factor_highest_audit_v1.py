#!/usr/bin/env python3
"""Audit complete factor-highest coverage against character and archived blocks."""

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
FULL = BASE / 'coupled_vector_320_full_factor_highest_v1.json'
FACTORS = BASE / 'coupled_vector_320_morita_factorized_scalar_v1.json'
EVEN = BASE / 'coupled_vector_320_even_factor_degree4_highest_v1.json'
ODD = BASE / 'coupled_vector_320_odd_factor_degree5_new_highest_v1.json'
SPINOR = BASE / 'coupled_vector_320_source_spinor_factor_highest_v1.json'
OUT = BASE / 'coupled_vector_320_full_factor_highest_audit_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    full = json.loads(FULL.read_text())
    factors = json.loads(FACTORS.read_text())
    assert full['passed'] and factors['passed']
    assert full['completed_irrep_blocks'] == 52
    for name, block in full['factors'].items():
        expected = {','.join(map(str, row[:4])): row[4] for row in
                    factors['factor_decompositions'][name]}
        assert set(block) == set(expected)
        assert all(block[weight]['highest_lines'] == count and
                   block[weight]['exact_rank'] + count == block[weight]['ambient_columns']
                   for weight, count in expected.items())
    old_even = json.loads(EVEN.read_text())
    old_odd = json.loads(ODD.read_text())
    comparisons = 0
    for old, mapping in ((old_even, {'source': 'source_external_physical_even',
                                    'target': 'target_external_physical_odd'}),
                         (old_odd, {'source': 'source_external_physical_odd',
                                    'target': 'target_external_physical_even'})):
        for side, name in mapping.items():
            for block in old[side]:
                key = ','.join(map(str, block['weight_doubled']))
                assert block['basis'] == full['factors'][name][key]['basis']
                comparisons += 1
    spinor = json.loads(SPINOR.read_text())
    assert spinor['basis'] == full['factors']['source_external_physical_odd']['1,1,1,1']['basis']
    comparisons += 1
    assert comparisons == 17
    assert full['factor_highest_line_counts'] == {
        'source_external_physical_even': 62,
        'source_external_physical_odd': 45,
        'target_external_physical_even': 56,
        'target_external_physical_odd': 76,
    }
    report = {
        'schema': 'coupled-vector-320-full-factor-highest-audit-v1',
        'passed': True,
        'complete_factor_irrep_blocks': 52,
        'byte_identical_archived_basis_comparisons': comparisons,
        'factor_highest_line_counts': full['factor_highest_line_counts'],
        'character_multiplicities_and_exact_ranks_match': True,
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                         (FULL, FACTORS, EVEN, ODD, SPINOR, Path(__file__))},
        'boundary': 'Complete abstract external-physical factor highest bases, not yet the 393 source and 496 target invariant scalar lines or their integral operator matrix.'
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'comparisons': comparisons}))


if __name__ == '__main__':
    main()
