#!/usr/bin/env python3
"""Two-prime restricted k7 old-parent grade-seven screen."""

import gzip
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta6_image as sextic

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
RESIDUAL = BASE/'coupled_vector_320_t4_s4_grade7_joint_restricted_v1.json'
OUT = BASE/'coupled_vector_320_t4_s4_old_grade7_rank_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    residual_receipt = json.loads(RESIDUAL.read_text())
    assert residual_receipt['passed']
    residual_payload = ROOT/residual_receipt['payload']
    assert sha(residual_payload) == residual_receipt['payload_sha256']
    with gzip.open(residual_payload, 'rt') as handle:
        residual = {(a, alpha, mask): (re, im)
                    for a, alpha, mask, re, im in json.load(handle)['rows']}
    assert len(residual) == 9285
    columns = []
    labels = []
    bindings = [RESIDUAL, residual_payload, Path(__file__)]
    for label in ('36', '84', '126'):
        receipts = (sorted(BASE.glob(
            'coupled_vector_320_t4_s4_old_grade7_image_coupled_vector_320_t4_theta10_old_transport_k7_126_*_v2.json'))
            if label == '126' else
            [BASE/f'coupled_vector_320_t4_s4_old_grade7_image_k7_{label}_v1.json'])
        assert receipts
        for receipt_path in receipts:
            receipt = json.loads(receipt_path.read_text())
            assert receipt['passed']
            payload_path = ROOT/receipt['payload']
            assert sha(payload_path) == receipt['payload_sha256']
            with gzip.open(payload_path, 'rt') as handle:
                batch = json.load(handle)['columns']
            for item in batch:
                labels.append((item['k'], item['branch'], item['copy']))
                columns.append({(a, alpha, mask): (re, im)
                                for a, alpha, mask, re, im in item['rows']})
            bindings.extend((receipt_path, payload_path))
    assert len(columns) == len(labels) == len(set(labels)) == 78
    ranks = {}
    for prime in (65521, 65537):
        rank, pivots, chosen = sextic.rank_with_pivots(columns, prime)
        augmented, _, _ = sextic.rank_with_pivots(columns+[residual], prime)
        ranks[str(prime)] = {'old_k7_image': rank, 'with_residual': augmented}
        if prime == 65521:
            selected_rows, selected_columns = pivots, chosen
    assert ranks['65521'] == ranks['65537']
    report = {'schema': 'coupled-vector-320-t4-s4-old-grade7-rank-v1',
              'passed': True, 'restricted_residual_keys': len(residual),
              'old_k7_source_channels': len(columns),
              'source_labels': labels, 'ranks': ranks,
              'selected_pivot_rows': [[*key, component]
                                      for key, component in selected_rows],
              'selected_independent_columns': selected_columns,
              'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
              'boundary': 'Modular necessary screen only on 9,285 recorded joint grade-seven keys and k7 old channels. Exact solvability/obstruction, k8 and vector channels, off-support spill, grade-six guard and full fourth order remain open.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'ranks': ranks}))


if __name__ == '__main__':
    main()
