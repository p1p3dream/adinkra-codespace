#!/usr/bin/env python3
"""Incremental exact-support and two-prime rank screen for guarded grade-four images."""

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


def load(path, bindings, field='rows'):
    receipt = json.loads(path.read_text())
    assert receipt['passed']
    payload = ROOT/receipt['payload']
    assert sha(payload) == receipt['payload_sha256']
    bindings.extend((path, payload))
    with gzip.open(payload, 'rt') as handle:
        return receipt, json.load(handle)[field]


def main():
    bindings = [Path(__file__), Path(sextic.__file__)]
    defect, defect_rows = load(DEFECT, bindings)
    assert defect['nonzero_selected_grade4_residual_keys'] == 44529
    residual = {tuple(row[:3]): tuple(row[3:]) for row in defect_rows}
    columns = []
    labels = []
    for copy in (11, 16):
        path = BASE/f'coupled_vector_320_t4_s1_k4_84p_copy{copy}_full3_selected4_v1.json'
        receipt, rows = load(path, bindings, 'grade4_rows')
        assert receipt['full_grade3_image_zero']
        columns.append({tuple(row[:3]): tuple(row[3:]) for row in rows
                        if tuple(row[:3]) in residual})
        labels.append(f'k4_84p_copy{copy}')
    paths = sorted(BASE.glob('coupled_vector_320_t4_s1_k5_old_*_targeted4_v1.json'))
    for path in paths:
        receipt, rows = load(path, bindings)
        assert receipt['schema'] == 'coupled-vector-320-t4-s1-k5-old-targeted4-image-v1'
        columns.append({tuple(row[:3]): tuple(row[3:]) for row in rows})
        labels.append(f"k5_{receipt['branch']}_copy{receipt['copy']}")
    assert len(labels) == len(set(labels))
    covered = set().union(*(set(column) for column in columns))
    uncovered = set(residual)-covered
    ranks = {}
    for prime in (65521, 65537):
        rank, _, independent = sextic.rank_with_pivots(columns, prime)
        augmented, _, _ = sextic.rank_with_pivots(columns+[residual], prime)
        ranks[str(prime)] = {'image_rank': rank,
                             'with_residual': augmented,
                             'independent_labels': [labels[j] for j in independent]}
    out = BASE/f'coupled_vector_320_t4_s1_grade4_guarded_rank_{len(labels)}_v1.json'
    assert not out.exists()
    report = {
        'schema': 'coupled-vector-320-t4-s1-grade4-guarded-rank-screen-v1',
        'passed': True,
        'columns': len(labels),
        'labels': labels,
        'nonzero_by_column_on_residual': {label: len(column)
                                          for label, column in zip(labels, columns)},
        'residual_rows': len(residual),
        'covered_residual_rows': len(covered),
        'uncovered_residual_rows': len(uncovered),
        'uncovered_by_vector_index': dict(sorted(Counter(a for a, _, _ in uncovered).items())),
        'ranks': ranks,
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': 'Necessary span screen only on the 44,529 recorded nonzero grade-four rows. Off-support rows, untested channels and full target remain open. Individual k4 singletons have full grade-three zero receipts; k5 channels cannot lower grade three.',
    }
    out.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(out.relative_to(ROOT)),
                      'sha256': sha(out), 'columns': len(labels),
                      'uncovered': len(uncovered), 'ranks': ranks}), flush=True)


if __name__ == '__main__':
    main()
