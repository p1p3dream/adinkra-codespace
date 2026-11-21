#!/usr/bin/env python3
"""Check four independent saved grade-four source scalars against all-line shards."""

import gzip
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
NEW = BASE / 'coupled_vector_320_full_scalar_source_k4_v1.json'
OLD = BASE / 'coupled_vector_320_fk_degree2_84_survivor_grade4_scalar_basis_v1.json'
RADICAL = BASE / 'coupled_vector_320_radical_highest_k4_v1.json'
OUT = BASE / 'coupled_vector_320_full_scalar_source_k4_audit_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    new = json.loads(NEW.read_text())
    old = json.loads(OLD.read_text())
    radical = json.loads(RADICAL.read_text())['irreps']
    assert new['passed'] and old['passed']
    archive = json.loads(gzip.decompress(
        (ROOT / old['payload_path']).read_bytes()))['blocks']
    checks = []
    for old_summary, old_line in zip(old['blocks'], archive):
        block = next(i for i, x in enumerate(radical)
                     if x['highest_weight'] == old_summary['weight_doubled'])
        shard = new['shards'][block]
        assert shard['radical_irrep_index'] == block
        lines = json.loads(gzip.decompress(
            (ROOT / shard['payload_path']).read_bytes()))['lines']
        chosen = old_summary['source_highest_basis_index']
        current = lines[chosen]
        assert current['factor_line_index'] == chosen
        assert current['primitive_coefficients'] == old_line['primitive_coefficients']
        checks.append({'radical_irrep_index': block,
                       'factor_line_index': chosen,
                       'exact_tensor_records': len(current['primitive_coefficients']),
                       'cell_mismatches': 0})
    assert len(checks) == 4
    report = {
        'schema': 'coupled-vector-320-full-scalar-source-k4-audit-v1',
        'passed': True, 'checks': checks,
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                         (NEW, OLD, RADICAL, ROOT / old['payload_path'],
                          *(ROOT / shard['payload_path'] for shard in new['shards']),
                          Path(__file__))},
        'boundary': 'Byte-equal primitive tensor records for four archived grade-four scalar lines inside the complete 25-line source inventory. No full operator or physical-head inference.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'checked_records': sum(x['exact_tensor_records'] for x in checks)}))


if __name__ == '__main__':
    main()
