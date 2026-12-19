#!/usr/bin/env python3
"""Necessary joint old theta8 rank on original defect and grade-seven spill rows."""

import gzip
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta6_image as sextic

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
OLD = BASE/'coupled_vector_320_transverse_third_s3_old_exact_v1.json'
SPILL = BASE/'coupled_vector_320_transverse_third_s3_full_residual_v2.json.gz'
OUT = BASE/'coupled_vector_320_transverse_third_s3_spill_joint_rank_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(prefix):
    result = {}
    paths = sorted(BASE.glob(prefix+'*.json'))
    for path in paths:
        item = json.loads(path.read_text())
        assert item['passed']
        binary = ROOT/item['payload']
        assert sha(binary) == item['payload_sha256']
        with gzip.open(binary, 'rt') as handle:
            columns = json.load(handle)['columns']
        for col in columns:
            label = (col['k'], col['branch'], col['copy'])
            assert label not in result
            result[label] = {(a, alpha, mask): (re, im)
                             for a, alpha, mask, re, im in col['rows']}
    return result, paths


def main():
    assert not OUT.exists()
    old = json.loads(OLD.read_text())
    assert old['passed']
    original, original_paths = load('coupled_transverse_third_s3_selected_')
    spill, spill_paths = load('coupled_transverse_third_s3_spill_selected_')
    assert len(original) == 104 and len(spill) == 18
    assert all(label[0] in (7, 8) for label in spill)
    labels = sorted(set(original) | set(spill))
    assert len(labels) == 107
    columns = []
    for label in labels:
        col = dict(original.get(label, {}))
        for key, value in spill.get(label, {}).items():
            assert key not in col
            col[key] = value
        columns.append(col)
    with gzip.open(SPILL, 'rt') as handle:
        rows = json.load(handle)['rows']
    rhs = {(a, alpha, mask): (re, im)
           for a, alpha, mask, re, im in rows}
    assert len(rhs) == 28560
    results = {}
    for prime in (65521, 65537):
        rank = sextic.rank_with_pivots(columns, prime)[0]
        augmented = sextic.rank_with_pivots(columns+[rhs], prime)[0]
        results[str(prime)] = {'old_theta8_rank': rank,
                               'with_spill_rank': augmented,
                               'spill_new_direction': augmented-rank}
        print(prime, results[str(prime)], flush=True)
    report = {
        'schema': 'direct-splitting-coupled-vector-320-transverse-third-s3-spill-joint-rank-v1',
        'passed': True,
        'old_source_columns': len(columns),
        'source_labels': [list(x) for x in labels],
        'original_selected_target_keys': old['selected_target_coordinate_keys_checked'],
        'full_spill_target_keys': len(rhs),
        'two_prime_results': results,
        'bindings': {str(p.relative_to(ROOT)): sha(p) for p in
                     [OLD, SPILL, Path(__file__), *original_paths, *spill_paths]},
        'boundary': ('Necessary two-prime rank of the correction-delta system '
                     'on original selected defect rows and all grade-seven '
                     'spill rows. A zero rank increment requires an exact '
                     'solve and full replay. A nonzero increment excludes '
                     'only this fixed lower-order choice with the tested '
                     'old theta8 correction class, not vector corrections '
                     'or alternative lower-order representatives.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT)}))


if __name__ == '__main__':
    main()
