#!/usr/bin/env python3
"""Reduce exact joint k3/k4 images against the whole 1/256 grade-three probe."""

import gzip
import hashlib
import json
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
JOINT = BASE/'coupled_vector_320_t4_s1_grade23_joint_exact_v1.json'
GUARD = BASE/'coupled_vector_320_t4_s1_grade23_joint_k3_grade2_full_v1.json'
DEFECT = BASE/'coupled_vector_320_t4_s1_grade3_probe_residual_v1.json'
GROUPS = ((3, '36', 0, 15), (3, '126', 0, 5),
          (3, '126', 5, 10), (3, '126', 10, 15),
          (3, '126', 15, 20),
          (4, '84n', 0, 3), (4, '84n', 3, 8),
          (4, '84n', 8, 12), (4, '84n', 12, 16),
          (4, '84n', 16, 20), (4, '84n', 20, 24),
          (4, '84n', 24, 28), (4, '84n', 28, 32))
OUT = BASE/'coupled_vector_320_t4_s1_grade3_joint_selected_reduce_v1.json'
PAYLOAD = OUT.with_suffix('.json.gz')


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
    assert not OUT.exists() and not PAYLOAD.exists()
    joint = json.loads(JOINT.read_text())
    guard = json.loads(GUARD.read_text())
    assert joint['passed'] and guard['passed'] and guard['full_grade2_image_zero']
    scale = guard['integer_scale_of_candidate']
    denominator = joint['integer_multiplier_of_grade3_residual']
    assert scale == 16 and denominator == guard['joint_solution_denominator']
    bindings = [Path(__file__), JOINT, GUARD]
    defect_receipt, defect_data = load(DEFECT, bindings)
    assert defect_receipt['nonzero_selected_grade3_residual_keys'] == 26792
    out = defaultdict(lambda: [0, 0])
    original_keys = set()
    for a, alpha, mask, re, im in defect_data['rows']:
        key = (a, alpha, mask)
        original_keys.add(key)
        out[key] = [scale*denominator*re,
                    scale*denominator*im]
    assert len(original_keys) == 26792
    stats = []
    for k, branch, start, stop in GROUPS:
        path = BASE/f'coupled_vector_320_t4_s1_grade3_joint_k{k}_{branch}_{start}_{stop}_selected_v1.json'
        receipt, data = load(path, bindings)
        assert receipt['k'] == k and receipt['branch'] == branch
        assert receipt['group'] == [start, stop]
        assert receipt['integer_scale_of_joint_solution'] == scale
        assert receipt['joint_solution_denominator'] == denominator
        for a, alpha, mask, re, im in data['rows']:
            slot = out[a, alpha, mask]
            slot[0] += re
            slot[1] += im
        stats.append({'k': k, 'branch': branch, 'group': [start, stop],
                      'source_terms': receipt['source_terms'],
                      'forward_records': receipt['forward_records'],
                      'image_keys': receipt['nonzero_selected_image_keys']})
        print('group', k, branch, start, stop, 'visited', len(out), flush=True)
    original_nonzero = sum(bool(out[key][0] or out[key][1])
                           for key in original_keys)
    assert original_nonzero == 0
    residual = [[a, alpha, mask, re, im]
                for (a, alpha, mask), (re, im) in sorted(out.items())
                if re or im]
    with PAYLOAD.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(json.dumps({'schema': 'coupled-vector-320-t4-s1-grade3-joint-selected-reduce-payload-v1',
                                 'rows': residual}, separators=(',', ':')).encode())
    report = {
        'schema': 'coupled-vector-320-t4-s1-grade3-joint-selected-reduce-v1',
        'passed': True,
        'integer_scale_of_joint_solution': scale,
        'joint_solution_denominator': denominator,
        'groups': len(GROUPS),
        'source_terms': sum(item['source_terms'] for item in stats),
        'forward_records': sum(item['forward_records'] for item in stats),
        'original_nonzero_probe_rows': len(original_keys),
        'original_probe_residual_nonzero': original_nonzero,
        'visited_selected_target_keys': len(out),
        'nonzero_selected_grade3_residual_keys': len(residual),
        'selected_grade3_probe_zero': not residual,
        'first_nonzero': residual[:8],
        'stats': stats,
        'payload': str(PAYLOAD.relative_to(ROOT)),
        'payload_sha256': sha(PAYLOAD),
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': 'Whole 1/256 selected grade-three probe only. A zero result is not full grade-three equality. Grade four, source constraints, vector channels and irreducibility remain open.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'zero': not residual, 'nonzero': len(residual),
                      'visited': len(out)}), flush=True)


if __name__ == '__main__':
    main()
