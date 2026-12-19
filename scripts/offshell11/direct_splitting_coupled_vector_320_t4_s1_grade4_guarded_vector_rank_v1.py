#!/usr/bin/env python3
"""Necessary grade-four span with sampled old k4 nulls and available vector channels."""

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
SCALAR4 = BASE/'coupled_vector_320_t4_s1_k4_scalar_targeted4_v1.json'
SCALAR5 = BASE/'coupled_vector_320_t4_s1_k5_scalar_targeted4_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(path, bindings):
    report = json.loads(path.read_text())
    assert report['passed']
    payload = ROOT/report['payload']
    assert sha(payload) == report['payload_sha256']
    bindings.extend((path, payload))
    with gzip.open(payload, 'rt') as handle:
        return report, json.load(handle)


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
    counts = {'old_k4_sampled_null': 23}
    for stem, pattern in (
        ('old_k5', 'coupled_vector_320_t4_s1_k5_old_*_targeted4_v1.json'),
        ('vector_k4_vector9', 'coupled_vector_320_t4_s1_vector9_k4_copy*_targeted4_v1.json'),
        ('vector_k5_vector9', 'coupled_vector_320_t4_s1_vector9_k5_copy*_targeted4_v1.json'),
    ):
        paths = sorted(BASE.glob(pattern))
        counts[stem] = len(paths)
        for path in paths:
            report, data = load(path, bindings)
            columns.append({tuple(row[:3]): tuple(row[3:]) for row in data['rows']})
            if stem == 'old_k5':
                labels.append(f"old_k5_{report['branch']}_copy{report['copy']}")
            else:
                labels.append(f"{stem}_copy{report['copy']}")
    for stem, path in (('vector_k4_scalar', SCALAR4), ('vector_k5_scalar', SCALAR5)):
        report, data = load(path, bindings)
        counts[stem] = len(data['columns'])
        for col in data['columns']:
            columns.append({tuple(row[:3]): tuple(row[3:]) for row in col['rows']})
            labels.append(f"{stem}_copy{col['copy']}_leg{col['null_leg']}")
    assert len(labels) == len(set(labels))
    ranks = {}
    for prime in (65521, 65537):
        rank, _, independent = sextic.rank_with_pivots(columns, prime)
        augmented, _, _ = sextic.rank_with_pivots(columns+[residual], prime)
        ranks[str(prime)] = {'image_rank': rank, 'with_residual': augmented,
                             'independent_labels': [labels[j] for j in independent]}
        print(prime, rank, augmented, flush=True)
    out = BASE/f'coupled_vector_320_t4_s1_grade4_guarded_vector_rank_{len(labels)}_v1.json'
    assert not out.exists()
    report = {
        'schema': 'coupled-vector-320-t4-s1-grade4-guarded-vector-rank-v1',
        'passed': True, 'columns': len(labels), 'counts': counts,
        'labels': labels, 'residual_rows': len(residual), 'ranks': ranks,
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': 'Necessary span test on recorded grade-four residual rows only. Old k4 directions are sampled-grade-three nulls except two full-null singletons; vector k4 columns are not grade-three guarded. Untested old k5 copies, full target and lower-grade choices remain open.',
    }
    out.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(out.relative_to(ROOT)), 'sha256': sha(out),
                      'counts': counts, 'ranks': ranks}), flush=True)


if __name__ == '__main__':
    main()
