#!/usr/bin/env python3
"""Complete 78-channel old-k3 image rank on the 1/256 grade-two probe."""

import gzip
import hashlib
import json
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_t4_s1_grade2_old_k3_probe_v1 as probe
import direct_splitting_fourform330_d1_320_theta6_image as sextic

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
DEFECT = BASE/'coupled_vector_320_t4_s1_grade2_full_v1.json'
OUT = BASE/'coupled_vector_320_t4_s1_grade2_old_k3_probe_screen_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def images():
    ranges = {'36': ((0, 15),),
              '84': ((0, 5), (5, 10), (10, 15), (15, 20)),
              '126': ((0, 5), (5, 10), (10, 15), (15, 20), (20, 23))}
    return [BASE/f'coupled_vector_320_t4_s1_grade2_old_k3_{label}_{start}_{stop}_probe_v1.json'
            for label, batches in ranges.items() for start, stop in batches]


def main():
    assert not OUT.exists()
    defect_receipt = json.loads(DEFECT.read_text())
    assert defect_receipt['passed']
    defect_payload = ROOT/defect_receipt['payload']
    assert sha(defect_payload) == defect_receipt['payload_sha256']
    with gzip.open(defect_payload, 'rt') as handle:
        defect_rows = json.load(handle)['rows']
    defect = {(a, alpha, mask): (re, im)
              for a, alpha, mask, re, im in defect_rows
              if probe.probe_selected(a, alpha, mask)}
    assert len(defect) == 9105
    labels = []
    columns = []
    bindings = [DEFECT, defect_payload, Path(probe.__file__), Path(__file__)]
    for path in images():
        receipt = json.loads(path.read_text())
        assert receipt['passed']
        payload = ROOT/receipt['payload']
        assert sha(payload) == receipt['payload_sha256']
        with gzip.open(payload, 'rt') as handle:
            batch = json.load(handle)['columns']
        for item in batch:
            labels.append((item['k'], item['branch'], item['copy']))
            columns.append({(a, alpha, mask): (re, im)
                            for a, alpha, mask, re, im in item['rows']})
        bindings.extend((path, payload))
    assert len(labels) == len(set(labels)) == 78
    assert Counter(branch for _, branch, _ in labels) == {
        '36': 15, '84p': 20, '84n': 20, '126': 23}
    ranks = {}
    for prime in (65521, 65537):
        rank, _, _ = sextic.rank_with_pivots(columns, prime)
        augmented, _, _ = sextic.rank_with_pivots(columns+[defect], prime)
        ranks[str(prime)] = {'old_k3_image': rank, 'with_defect': augmented}
    assert ranks['65521'] == ranks['65537'] == {
        'old_k3_image': 23, 'with_defect': 23}
    report = {'schema': 'coupled-vector-320-t4-s1-grade2-old-k3-probe-screen-v1',
              'passed': True, 'probe_modulus': 256,
              'sampled_nonzero_residual_keys': len(defect),
              'old_k3_channels': len(columns),
              'zero_image_channels': sum(not col for col in columns),
              'ranks': ranks,
              'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
              'boundary': 'Complete old-k3 channel inventory on a necessary 1/256 subset of nonzero grade-two residual rows. Full-target membership and adjacent-grade preservation remain separate.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'ranks': ranks,
                      'zero_image_channels': report['zero_image_channels']}), flush=True)


if __name__ == '__main__':
    main()
