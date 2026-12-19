#!/usr/bin/env python3
"""Audit complete physical factor coverage against archived exact joins."""

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
FULL = BASE / 'coupled_vector_320_full_factor_physical_v1.json'
HIGHEST = BASE / 'coupled_vector_320_full_factor_highest_v1.json'
EVEN = BASE / 'coupled_vector_320_full_even_factor_physical_v1.json'
ODD = BASE / 'coupled_vector_320_full_odd_factor_physical_v1.json'
OLD_EVEN = BASE / 'coupled_vector_320_even_factor_degree4_physical_v1.json'
OLD_ODD = BASE / 'coupled_vector_320_odd_factor_degree5_new_physical_v1.json'
OUT = BASE / 'coupled_vector_320_full_factor_physical_audit_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert json.loads(FULL.read_text())['passed']
    highest = json.loads(HIGHEST.read_text())['factors']
    current_even = json.loads(EVEN.read_text())
    current_odd = json.loads(ODD.read_text())
    assert current_even['passed'] and current_odd['passed']
    mapping = ((current_even, 'source', 'source_external_physical_even'),
               (current_even, 'target', 'target_external_physical_odd'),
               (current_odd, 'source', 'source_external_physical_odd'),
               (current_odd, 'target', 'target_external_physical_even'))
    for current, side, name in mapping:
        assert {','.join(map(str, block['weight_doubled'])) for block in current[side]} == set(highest[name])
        assert all(len(block['lines']) == highest[name][
                   ','.join(map(str, block['weight_doubled']))]['highest_lines']
                   for block in current[side])
    comparisons = 0
    for current, old_path in ((current_even, OLD_EVEN), (current_odd, OLD_ODD)):
        old = json.loads(old_path.read_text())
        for side in ('source', 'target'):
            lookup = {tuple(block['weight_doubled']): block['lines']
                      for block in current[side]}
            for block in old[side]:
                assert block['lines'] == lookup[tuple(block['weight_doubled'])]
                comparisons += 1
    assert comparisons == 16
    report = {
        'schema': 'coupled-vector-320-full-factor-physical-audit-v1',
        'passed': True,
        'complete_factor_blocks': 52,
        'byte_identical_archived_physical_blocks': comparisons,
        'source_even_lines': sum(len(x['lines']) for x in current_even['source']),
        'source_odd_lines': sum(len(x['lines']) for x in current_odd['source']),
        'target_even_lines': sum(len(x['lines']) for x in current_odd['target']),
        'target_odd_lines': sum(len(x['lines']) for x in current_even['target']),
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                         (FULL, HIGHEST, EVEN, ODD, OLD_EVEN, OLD_ODD,
                          Path(__file__))},
        'boundary': 'Complete physical factor highest coverage only, not the 393/496 scalar pairing or complete integral operator matrix.'
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'comparisons': comparisons}))


if __name__ == '__main__':
    main()
