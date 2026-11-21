#!/usr/bin/env python3
"""Necessary grade-four span after adding four vector-parent k4 scalar channels."""

import gzip
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta6_image as sextic

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
DEFECT = BASE/'coupled_vector_320_t4_s1_grade4_joint_selected_reduce_v1.json'
NULL = BASE/'coupled_vector_320_t4_s1_grade4_k4_84_sampled_null_images_v1.json'
VECTOR = BASE/'coupled_vector_320_t4_s1_k4_scalar_targeted4_v1.json'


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
    _, data = load(DEFECT, bindings)
    residual = {tuple(row[:3]): tuple(row[3:]) for row in data['rows']}
    assert len(residual) == 44529
    null, data = load(NULL, bindings)
    assert null['directions'] == 23
    columns = [{tuple(row[:3]): tuple(row[3:]) for row in col['rows']}
               for col in data['columns']]
    labels = [col['label'] for col in data['columns']]
    k5_paths = sorted(BASE.glob('coupled_vector_320_t4_s1_k5_old_*_targeted4_v1.json'))
    for path in k5_paths:
        receipt, data = load(path, bindings)
        columns.append({tuple(row[:3]): tuple(row[3:]) for row in data['rows']})
        labels.append(f"k5_{receipt['branch']}_copy{receipt['copy']}")
    vector, data = load(VECTOR, bindings)
    assert vector['columns'] == 4
    for col in data['columns']:
        columns.append({tuple(row[:3]): tuple(row[3:]) for row in col['rows']})
        labels.append(f"vector_scalar_copy{col['copy']}_leg{col['null_leg']}")
    assert len(labels) == len(set(labels))
    ranks = {}
    for prime in (65521, 65537):
        rank, _, independent = sextic.rank_with_pivots(columns, prime)
        augmented, _, _ = sextic.rank_with_pivots(columns+[residual], prime)
        ranks[str(prime)] = {'image_rank': rank, 'with_residual': augmented,
                             'independent_labels': [labels[j] for j in independent]}
        print(prime, rank, augmented, flush=True)
    out = BASE/f'coupled_vector_320_t4_s1_grade4_vector_scalar_rank_{len(labels)}_v1.json'
    assert not out.exists()
    report = {
        'schema': 'coupled-vector-320-t4-s1-grade4-vector-scalar-rank-v1',
        'passed': True, 'columns': len(labels), 'k4_sampled_null_directions': 23,
        'k5_old_columns': len(k5_paths), 'vector_k4_scalar_columns': 4,
        'labels': labels, 'residual_rows': len(residual), 'ranks': ranks,
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': 'Necessary span screen on recorded grade-four residual rows. Old k4 directions have only sampled grade-three nullity except full-null singletons 11 and 16. Vector k4 scalar columns are not grade-three guarded. Off-support rows and untested channels remain open.',
    }
    out.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(out.relative_to(ROOT)), 'sha256': sha(out),
                      'ranks': ranks}), flush=True)


if __name__ == '__main__':
    main()
