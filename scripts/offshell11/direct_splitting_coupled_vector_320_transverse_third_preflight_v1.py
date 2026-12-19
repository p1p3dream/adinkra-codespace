#!/usr/bin/env python3
"""Exact support and channel inventory for the transverse third-order gate."""

import hashlib
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_scalar_gate as scalar

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
SOURCES = [
    BASE / 'coupled_vector_320_theta2_second_selected_exact_v1.json',
    BASE / 'coupled_vector_320_transverse_mixed_second_exact_v1.json',
    BASE / 'coupled_vector_320_transverse_pure_second_exact_v1.json',
]
LABELS = BASE / 'theta6_image.json'
CHAR = BASE / 'theta8_preflight.json'
OUT = BASE / 'coupled_vector_320_transverse_third_preflight_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    data = [json.loads(path.read_text()) for path in SOURCES]
    assert all(x['passed'] for x in data)
    labels = json.loads(LABELS.read_text())['source_channel_labels']
    inventory = json.loads(CHAR.read_text())['theta8_source_by_radical_degree']
    counts = [x['physical_total'] for x in inventory]
    assert counts == [3, 15, 32, 57, 66, 57, 32, 15, 3]
    grades = []
    for x in data:
        count = Counter(labels[j][1] for j, _, _ in
                        x['nonzero_old_fourform_theta6_terms'])
        grades.append(dict(sorted(count.items())))
    g, c, _ = scalar.frame()
    p_v, p_w = c @ g[1], c @ g[6]
    block_v = [[int(np.count_nonzero(p_v[i:i+16, j:j+16]))
                for j in (0, 16)] for i in (0, 16)]
    block_w = [[int(np.count_nonzero(p_w[i:i+16, j:j+16]))
                for j in (0, 16)] for i in (0, 16)]
    assert block_v == [[0, 0], [0, 16]]
    assert block_w == [[16, 0], [0, 0]]
    source_grades = [set(row) for row in grades]
    target_grades = {
        's^0': source_grades[0],
        's^1': {k+1 for k in source_grades[0]} | source_grades[1],
        's^2': {k+1 for k in source_grades[1]} | source_grades[2],
        's^3': {k+1 for k in source_grades[2]},
    }
    # An ordinary theta derivative can preserve or lower radical grade.
    correction_grades = {key: sorted(set(row) | {k+1 for k in row})
                         for key, row in target_grades.items()}
    report = {
        'schema': 'direct-splitting-coupled-vector-320-transverse-third-preflight-v1',
        'passed': True,
        'theta6_correction_grade_multiplicities': grades,
        'momentum_spinor_blocks': {'v1': block_v, 'w1': block_w},
        'momentum_grade_shift': {'v1': 0, 'w1': 1},
        'theta7_defect_possible_grades': {k: sorted(v) for k, v in target_grades.items()},
        'theta8_old_source_necessary_grades': correction_grades,
        'theta8_old_source_channel_counts': {
            k: sum(counts[j] for j in row) for k, row in correction_grades.items()},
        'theta8_old_total_channels': sum(counts),
        'bindings': {str(p.relative_to(ROOT)): sha(p) for p in
                     (*SOURCES, LABELS, CHAR, Path(__file__))},
        'boundary': ('Support and character inventory only. Some predicted '
                     'grades may cancel in the actual defect. Counts are '
                     'available old four-form channels, not ranks or proof '
                     'of third-order liftability. Vector corrections and '
                     'physical-image constraints remain separate.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'counts': report['theta8_old_source_channel_counts']}))


if __name__ == '__main__':
    main()
