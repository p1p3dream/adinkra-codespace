#!/usr/bin/env python3
"""Certify identical nonzero support for the full grade-three baselines."""

import gzip
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
DEFECT = BASE/'coupled_vector_320_t4_s1_grade3_full_defect_v1.json'
RESIDUAL = BASE/'coupled_vector_320_t4_s1_grade3_full_residual_v1.json'
OUT = BASE/'coupled_vector_320_t4_s1_grade3_baseline_support_audit_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(path):
    receipt = json.loads(path.read_text())
    assert receipt['passed']
    payload = ROOT/receipt['payload']
    assert sha(payload) == receipt['payload_sha256']
    with gzip.open(payload, 'rt') as handle:
        rows = json.load(handle)['rows']
    return receipt, payload, rows


def main():
    assert not OUT.exists()
    defect, defect_payload, defect_rows = load(DEFECT)
    residual, residual_payload, residual_rows = load(RESIDUAL)
    assert len(defect_rows) == defect['full_grade3_nonzero_target_keys']
    assert len(residual_rows) == residual['nonzero_full_grade3_residual_keys']
    assert len(defect_rows) == len(residual_rows) == 6831296
    assert all(a[:3] == b[:3] for a, b in zip(defect_rows, residual_rows))
    paths = (DEFECT, defect_payload, RESIDUAL, residual_payload, Path(__file__))
    report = {
        'schema': 'coupled-vector-320-t4-s1-grade3-baseline-support-audit-v1',
        'passed': True,
        'nonzero_support_keys': len(defect_rows),
        'full_defect_and_lower_grade_residual_support_identical': True,
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in paths},
        'boundary': 'This audit compares support only; equality of coefficient values and cancellation by later corrections are separate claims.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)),
                      'sha256': sha(OUT), 'keys': len(defect_rows)}), flush=True)


if __name__ == '__main__':
    main()
