#!/usr/bin/env python3
"""Reduce all new correction images against the selected grade-four defect."""

import gzip
import hashlib
import json
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
SOLUTION = BASE/'coupled_vector_320_t4_s1_grade1234_exact_selected_candidate_v1.json'
GRADE2 = BASE/'coupled_vector_320_t4_s1_grade2_new_candidate_full_guard_v1.json'
BASELINE = BASE/'coupled_vector_320_t4_s1_grade4_joint_selected_reduce_v1.json'
GROUPS = ((4, '84n', 0, 3), (4, '84n', 3, 8),
          (4, '84n', 8, 12), (4, '84n', 12, 16),
          (4, '84n', 16, 20), (4, '84n', 20, 24),
          (4, '84n', 24, 28),
          (4, 'vector_scalar', 0, 1), (4, 'vector_scalar', 1, 2))
OUT = BASE/'coupled_vector_320_t4_s1_grade4_new_candidate_selected_reduce_v1.json'
PAYLOAD = OUT.with_suffix('.json.gz')


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_rows(path, bindings):
    receipt = json.loads(path.read_text())
    assert receipt['passed']
    payload = ROOT/receipt['payload']
    assert sha(payload) == receipt['payload_sha256']
    bindings.update((path, payload))
    with gzip.open(payload, 'rt') as handle:
        return receipt, json.load(handle)['rows']


def main():
    assert not OUT.exists() and not PAYLOAD.exists()
    solution = json.loads(SOLUTION.read_text())
    grade2 = json.loads(GRADE2.read_text())
    assert solution['passed'] and grade2['passed'] and grade2['full_grade2_zero']
    common = solution['common_integer_multiplier']
    bindings = {Path(__file__), SOLUTION, GRADE2}
    baseline, rows = load_rows(BASELINE, bindings)
    assert baseline['nonzero_selected_grade4_residual_keys'] == 44529
    out = defaultdict(lambda: [0, 0])
    original_keys = set()
    for a, alpha, mask, re, im in rows:
        key = (a, alpha, mask)
        original_keys.add(key)
        out[key] = [common*re, common*im]
    assert len(original_keys) == 44529
    stats = []
    for k, branch, start, stop in GROUPS:
        stem = (f'coupled_vector_320_t4_s1_grade4_new_candidate_'
                f'k{k}_{branch}_{start}_{stop}_selected_v1')
        receipt, image = load_rows(BASE/f'{stem}.json', bindings)
        assert receipt['k'] == k and receipt['branch'] == branch
        assert receipt['group'] == [start, stop]
        assert receipt['integer_source_multiplier'] == common
        assert len(image) == receipt['nonzero_selected_grade4_image_keys']
        for a, alpha, mask, re, im in image:
            slot = out[a, alpha, mask]
            slot[0] += re
            slot[1] += im
        stats.append({'k': k, 'branch': branch, 'group': [start, stop],
                      'source_terms': receipt['source_terms'],
                      'source_keys': receipt['source_keys'],
                      'forward_records': receipt['forward_records'],
                      'nonzero_image_keys': len(image)})
        print('GROUP', k, branch, start, stop, 'visited', len(out), flush=True)
    residual = [[a, alpha, mask, re, im]
                for (a, alpha, mask), (re, im) in sorted(out.items()) if re or im]
    offsupport = sum(tuple(row[:3]) not in original_keys for row in residual)
    with PAYLOAD.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(json.dumps({'schema': 'coupled-vector-320-t4-s1-grade4-new-candidate-selected-reduce-payload-v1',
                                 'rows': residual}, separators=(',', ':')).encode())
    report = {
        'schema': 'coupled-vector-320-t4-s1-grade4-new-candidate-selected-reduce-v1',
        'passed': not residual, 'selected_grade4_zero': not residual,
        'integer_source_multiplier': common,
        'original_nonzero_selected_keys': len(original_keys),
        'visited_selected_grade4_target_keys': len(out),
        'nonzero_selected_grade4_residual_keys': len(residual),
        'nonzero_initially_zero_selected_keys': offsupport,
        'first_nonzero': residual[:8], 'groups': stats,
        'source_terms': sum(item['source_terms'] for item in stats),
        'forward_records': sum(item['forward_records'] for item in stats),
        'payload': str(PAYLOAD.relative_to(ROOT)),
        'payload_sha256': sha(PAYLOAD),
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': 'Complete 1/32 selected projected grade-four target for the fixed candidate, including initially zero selected rows. A zero result is still not a full-target fourth-order certificate.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)),
                      'sha256': sha(OUT), 'selected_zero': not residual,
                      'nonzero': len(residual), 'offsupport': offsupport,
                      'visited': len(out)}), flush=True)


if __name__ == '__main__':
    main()
