#!/usr/bin/env python3
"""Complete old-only selected grade-zero/one/two screen for fixed-null fourth order."""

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
DEFECT = BASE/'coupled_vector_320_t4_s0_grade012_joint_full_v1.json'
GRADE0 = BASE/'coupled_vector_320_t4_s0_grade0_old_screen_v1.json'
OUT = BASE/'coupled_vector_320_t4_s0_old_joint_screen_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def image_receipts():
    ordinary = [
        BASE/f'coupled_vector_320_t4_s0_old_grade{target}_image_k{k}_{label}_v1.json'
        for target, families in (
            (1, ((1, '36'), (1, '84'), (1, '126'),
                 (2, '36'), (2, '84'), (2, '126'))),
            (2, ((2, '36'), (2, '84'), (2, '126'),
                 (3, '36'))))
        for k, label in families]
    batches = [
        BASE/f'coupled_vector_320_t4_s0_old_grade2_image_k3_{label}_{start}_{stop}_v2.json'
        for label, ranges in (('84', ((0, 5), (5, 10), (10, 15), (15, 20))),
                              ('126', ((0, 5), (5, 10), (10, 15),
                                       (15, 20), (20, 23))))
        for start, stop in ranges]
    return [GRADE0]+ordinary+batches


def main():
    assert not OUT.exists()
    defect_receipt = json.loads(DEFECT.read_text())
    assert defect_receipt['passed']
    defect_payload = ROOT/defect_receipt['payload']
    assert sha(defect_payload) == defect_receipt['payload_sha256']
    with gzip.open(defect_payload, 'rt') as handle:
        residual = json.load(handle)['rows']
    defect = {(a, alpha, mask): (re, im)
              for a, alpha, mask, re, im in residual
              if sextic.selected(a, alpha, mask)}
    assert len(defect) > 0
    by_label = {}
    bindings = [DEFECT, defect_payload, Path(__file__)]
    for path in image_receipts():
        receipt = json.loads(path.read_text())
        assert receipt['passed']
        payload = ROOT/receipt['payload']
        assert sha(payload) == receipt['payload_sha256']
        with gzip.open(payload, 'rt') as handle:
            batch = json.load(handle)['columns']
        for item in batch:
            label = (item['k'], item['branch'], item['copy'])
            column = by_label.setdefault(label, {})
            rows = {(a, alpha, mask): (re, im)
                    for a, alpha, mask, re, im in item['rows']}
            assert not set(column) & set(rows)
            column.update(rows)
        bindings.extend((path, payload))
    labels = sorted(by_label)
    columns = [by_label[label] for label in labels]
    counts = Counter(label[0] for label in labels)
    assert counts == {0: 3, 1: 15, 2: 46, 3: 78}
    assert len(columns) == 142
    selected = set(defect)
    for column in columns:
        selected.update(column)
    ranks = {}
    for prime in (65521, 65537):
        rank, _, _ = sextic.rank_with_pivots(columns, prime)
        augmented, _, _ = sextic.rank_with_pivots(columns+[defect], prime)
        ranks[str(prime)] = {'old_image': rank, 'with_residual': augmented}
    assert ranks['65521'] == ranks['65537']
    report = {'schema': 'coupled-vector-320-t4-s0-old-joint-screen-v1',
              'passed': True, 'old_source_channels': len(columns),
              'old_channels_by_grade': dict(sorted(counts.items())),
              'selected_residual_keys': len(defect),
              'selected_union_keys': len(selected),
              'ranks': ranks,
              'bindings': {str(path.relative_to(ROOT)): sha(path)
                           for path in bindings},
              'boundary': 'Complete old-parent theta-ten selected grade-zero/one/two test for the fixed lower-order representative. A rank jump excludes old-only correction but not vector channels or changed lower representatives. No jump gives only selected solvability pending full and adjacent-grade checks.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'ranks': ranks, 'union_keys': len(selected)}, sort_keys=True))


if __name__ == '__main__':
    main()
