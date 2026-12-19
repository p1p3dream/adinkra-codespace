#!/usr/bin/env python3
"""Locate the old source-constraint interface of the coupled scalar seed."""

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
LOW = ROOT / 'results/direct_splitting_fourform330_d1_20261031/null320_lowtype.json'
CHAR = ROOT / 'results/direct_splitting_grade14_strict_source_character_20261031/receipt.json'
FIRST = ROOT / 'results/direct_splitting_fourform330_first_20261031/receipt.json'
OUT = ROOT / 'results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_source_typing_preflight_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    low = json.loads(LOW.read_text())
    char = json.loads(CHAR.read_text())
    first = json.loads(FIRST.read_text())
    assert low['passed'] and char['passed'] and first['passed']
    seed = low['kernel_basis'][0]
    assert [i for i, coefficient in enumerate(seed) if coefficient] == [2, 4, 6]
    parts = [
        {'channel': low['channels'][i], 'coefficient': seed[i],
         'L330_scalar_contribution': low['L330_values'][i][0]}
        for i in (2, 4, 6)
    ]
    assert sum(x['L330_scalar_contribution'] for x in parts) == 2112
    assert char['multiplicities']['672_in_128_tensor_84'] == 1
    assert first['source_36_constraint_reason'].startswith('M_sigma image has no 36')
    report = {
        'schema': 'direct-splitting-coupled-vector-320-source-typing-preflight-v1',
        'passed': True,
        'leading_scalar_positive_seed_parts': parts,
        'leading_total_L330_scalar': 2112,
        'external_36_status': 'Guaranteed in both C_sigma branches by the complete K36 source theorem',
        'external_84_status': ('Not automatic: M_sigma image contains Spin9 type 84, '
                               'and 672 occurs once in 128 tensor 84, so the '
                               'N_old target also admits an 84 channel. Actual '
                               'operator residuals on both 84 components are required.'),
        'bindings': {str(p.relative_to(ROOT)): sha(p)
                     for p in (LOW, CHAR, FIRST, Path(__file__))},
        'boundary': ('Character compatibility does not prove either 84 '
                     'component violates C_sigma. The finite through-second '
                     'projected-equation lift is not yet an old constrained '
                     'source or an intrinsic Fhat physical scalar.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'parts': parts}))


if __name__ == '__main__':
    main()
