#!/usr/bin/env python3
"""Joint selected grade-two guard and grade-three old k3/k4 image rank."""

import gzip
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta6_image as sextic

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
K3_GROUPS = ('36_0_15', '126_0_5', '126_5_10',
             '126_10_15', '126_15_20', '126_20_23')
K4_GROUPS = ((0, 3), (3, 8), (8, 12), (12, 16),
             (16, 20), (20, 24), (24, 28), (28, 32))
DEFECT = BASE/'coupled_vector_320_t4_s1_grade3_probe_residual_v1.json'
OUT = BASE/'coupled_vector_320_t4_s1_grade23_k3_old84_joint_probe_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(path, bindings):
    receipt = json.loads(path.read_text())
    assert receipt['passed']
    payload = ROOT/receipt['payload']
    assert sha(payload) == receipt['payload_sha256']
    bindings.extend((path, payload))
    with gzip.open(payload, 'rt') as handle:
        return json.load(handle)


def dictionary(rows):
    return {(a, alpha, mask): (re, im)
            for a, alpha, mask, re, im in rows}


def main():
    assert not OUT.exists()
    bindings = [Path(__file__), Path(sextic.__file__)]
    grade2 = []
    grade3 = []
    labels = []
    for stem in K3_GROUPS:
        pair = []
        for grade in (2, 3):
            path = BASE/f'coupled_vector_320_t4_s1_grade{grade}_old_k3_{stem}_probe_v1.json'
            pair.append(load(path, bindings)['columns'])
        assert [(item['branch'], item['copy']) for item in pair[0]] == [
            (item['branch'], item['copy']) for item in pair[1]]
        for left, right in zip(*pair):
            assert left['k'] == right['k'] == 3
            grade2.append(dictionary(left['rows']))
            grade3.append(dictionary(right['rows']))
            labels.append([3, left['branch'], left['copy']])
    assert len(grade2) == len(grade3) == len(labels) == 38
    columns = []
    for left, right in zip(grade2, grade3):
        assert not (set(left) & set(right))
        columns.append(left | right)
    for start, stop in K4_GROUPS:
        path = BASE/f'coupled_vector_320_t4_s1_grade3_old_k4_84_{start}_{stop}_probe_v1.json'
        for item in load(path, bindings)['columns']:
            assert item['k'] == 4
            columns.append(dictionary(item['rows']))
            labels.append([4, item['branch'], item['copy']])
    assert len(columns) == len(labels) == 102
    defect = dictionary(load(DEFECT, bindings)['rows'])
    assert len(defect) == 26792
    ranks = {}
    for prime in (65521, 65537):
        lower, _, _ = sextic.rank_with_pivots(grade2, prime)
        joint, _, independent = sextic.rank_with_pivots(columns, prime)
        augmented, _, chosen = sextic.rank_with_pivots(columns+[defect], prime)
        assert lower == 23
        ranks[str(prime)] = {'grade2_k3': lower,
                             'joint_grade2_guard_grade3_image': joint,
                             'with_grade3_residual': augmented,
                             'residual_in_selected_span': joint == augmented}
        print('prime', prime, lower, joint, augmented, flush=True)
    report = {
        'schema': 'coupled-vector-320-t4-s1-grade23-k3-old84-joint-probe-v1',
        'passed': True,
        'k3_channels': 38,
        'old_k4_84_channels': 64,
        'joint_columns': len(columns),
        'ranks': ranks,
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': 'Necessary joint rank only on nonzero sampled grade-two and grade-three residual rows. Old k3 84, old k4 36/126, vector parent, full grade-two nullspace, zero-residual rows, grade four and irreducibility remain open.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'ranks': ranks}), flush=True)


if __name__ == '__main__':
    main()
