#!/usr/bin/env python3
"""Necessary residual-row span test for old k4 sampled nulls and available k5 images."""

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
NULL = BASE/'coupled_vector_320_t4_s1_grade4_k4_84_sampled_null_images_v1.json'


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
    null, data = load(NULL, bindings)
    assert null['directions'] == 23
    columns = [{tuple(row[:3]): tuple(row[3:]) for row in col['rows']}
               for col in data['columns']]
    labels = [col['label'] for col in data['columns']]
    k5_paths = sorted(BASE.glob('coupled_vector_320_t4_s1_k5_old_*_targeted4_v1.json'))
    for path in k5_paths:
        receipt, data = load(path, bindings)
        assert receipt['schema'] == 'coupled-vector-320-t4-s1-k5-old-targeted4-image-v1'
        columns.append({tuple(row[:3]): tuple(row[3:]) for row in data['rows']})
        labels.append(f"k5_{receipt['branch']}_copy{receipt['copy']}")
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
    out = BASE/f'coupled_vector_320_t4_s1_grade4_k4_k5_joint_rank_{len(labels)}_v1.json'
    assert not out.exists()
    report = {
        'schema': 'coupled-vector-320-t4-s1-grade4-k4-k5-joint-rank-v1',
        'passed': True, 'columns': len(labels), 'k4_directions': null['directions'],
        'k5_columns': len(k5_paths), 'labels': labels,
        'residual_rows': len(residual), 'covered_residual_rows': len(covered),
        'uncovered_residual_rows': len(uncovered),
        'uncovered_by_vector_index': dict(sorted(Counter(a for a, _, _ in uncovered).items())),
        'ranks': ranks,
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': 'Necessary span test on recorded grade-four residual rows only. k4 nulls are sampled-grade-three nulls, except separately certified full-null singletons 11 and 16. Untested k5 copies, off-support grade-four rows, and full-grade-three guards remain open.',
    }
    out.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(out.relative_to(ROOT)), 'sha256': sha(out),
                      'columns': len(labels), 'uncovered': len(uncovered), 'ranks': ranks}), flush=True)


if __name__ == '__main__':
    main()
