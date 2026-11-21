#!/usr/bin/env python3
"""Necessary residual-row rank screen for every old k4 and available old k5 channel."""

import gzip
import hashlib
import json
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta6_image as sextic

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
DEFECT = BASE/'coupled_vector_320_t4_s1_grade4_joint_selected_reduce_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(path, bindings):
    receipt = json.loads(path.read_text())
    assert receipt['passed']
    payload = ROOT/receipt['payload']
    assert sha(payload) == receipt['payload_sha256']
    bindings.extend((path, payload))
    with gzip.open(payload, 'rt') as handle:
        return receipt, json.load(handle)


def main():
    bindings = [Path(__file__), Path(sextic.__file__)]
    defect, data = load(DEFECT, bindings)
    assert defect['nonzero_selected_grade4_residual_keys'] == 44529
    residual = {tuple(row[:3]): tuple(row[3:]) for row in data['rows']}
    columns, labels = [], []
    supports = {}
    for branch, total in (('36', 24), ('84p', 32), ('84n', 32), ('126', 30)):
        for copy in range(total):
            path = BASE/f'coupled_vector_320_t4_s1_k4_old_{branch}_copy{copy}_targeted4_v1.json'
            receipt, data = load(path, bindings)
            assert receipt['branch'] == branch and receipt['copy'] == copy
            columns.append({tuple(row[:3]): tuple(row[3:]) for row in data['rows']})
            labels.append(f'k4_{branch}_copy{copy}')
            supports[labels[-1]] = len(data['rows'])
    k5_paths = sorted(BASE.glob('coupled_vector_320_t4_s1_k5_old_*_targeted4_v1.json'))
    for path in k5_paths:
        receipt, data = load(path, bindings)
        assert receipt['schema'] == 'coupled-vector-320-t4-s1-k5-old-targeted4-image-v1'
        columns.append({tuple(row[:3]): tuple(row[3:]) for row in data['rows']})
        labels.append(f"k5_{receipt['branch']}_copy{receipt['copy']}")
        supports[labels[-1]] = len(data['rows'])
    assert len(labels) == len(set(labels))
    covered = set().union(*(set(col) for col in columns))
    uncovered = set(residual)-covered
    ranks = {}
    for prime in (65521, 65537):
        rank, _, independent = sextic.rank_with_pivots(columns, prime)
        augmented, _, _ = sextic.rank_with_pivots(columns+[residual], prime)
        ranks[str(prime)] = {'image_rank': rank, 'with_residual': augmented,
                             'independent_labels': [labels[j] for j in independent]}
        print(prime, rank, augmented, flush=True)
    out = BASE/f'coupled_vector_320_t4_s1_grade4_all_old_rank_{len(labels)}_v1.json'
    assert not out.exists()
    report = {
        'schema': 'coupled-vector-320-t4-s1-grade4-all-old-rank-v1',
        'passed': True, 'columns': len(labels), 'k4_columns': 118,
        'k5_columns': len(k5_paths), 'labels': labels,
        'nonzero_by_column_on_residual': supports,
        'residual_rows': len(residual), 'covered_residual_rows': len(covered),
        'uncovered_residual_rows': len(uncovered),
        'uncovered_by_vector_index': dict(sorted(Counter(a for a, _, _ in uncovered).items())),
        'ranks': ranks,
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': 'Necessary span screen on 44,529 recorded grade-four residual rows. This allows all old k4 channels without any grade-three guard, so any exclusion is stronger for this fixed candidate. Untested old k5 copies, vector-parent channels, other lower-grade solutions and off-support rows remain open.',
    }
    out.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(out.relative_to(ROOT)), 'sha256': sha(out),
                      'columns': len(labels), 'uncovered': len(uncovered), 'ranks': ranks}), flush=True)


if __name__ == '__main__':
    main()
