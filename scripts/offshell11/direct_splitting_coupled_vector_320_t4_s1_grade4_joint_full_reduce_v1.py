#!/usr/bin/env python3
"""Reduce the exact full grade-four defect and joint k4 images."""

import gzip
import hashlib
import json
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
JOINT = BASE/'coupled_vector_320_t4_s1_grade23_joint_exact_v1.json'
GUARD = BASE/'coupled_vector_320_t4_s1_grade23_joint_k3_grade2_full_v1.json'
GRADE3 = BASE/'coupled_vector_320_t4_s1_grade3_joint_full_reduce_v1.json'
SELECTED = BASE/'coupled_vector_320_t4_s1_grade4_joint_selected_reduce_v1.json'
DEFECT = BASE/'coupled_vector_320_t4_s1_grade4_full_defect_v1.json'
GROUPS = ((0, 3), (3, 8), (8, 12), (12, 16),
          (16, 20), (20, 24), (24, 28), (28, 32))
OUT = BASE/'coupled_vector_320_t4_s1_grade4_joint_full_reduce_v1.json'
PAYLOAD = OUT.with_suffix('.json.gz')
PRIOR_SCALE = 19*1903
SOURCE_SCALE = 16


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(path, bindings):
    receipt = json.loads(path.read_text())
    assert receipt['passed']
    payload = ROOT/receipt['payload']
    assert sha(payload) == receipt['payload_sha256']
    bindings.extend((path, payload))
    with gzip.open(payload, 'rt') as handle:
        return receipt, json.load(handle)['rows']


def main():
    assert not OUT.exists() and not PAYLOAD.exists()
    joint = json.loads(JOINT.read_text())
    guard = json.loads(GUARD.read_text())
    grade3 = json.loads(GRADE3.read_text())
    selected = json.loads(SELECTED.read_text())
    assert all(x['passed'] for x in (joint, guard, grade3, selected))
    assert guard['full_grade2_image_zero'] and grade3['full_grade3_zero']
    assert selected['selected_grade4_zero']
    assert guard['integer_scale_of_candidate'] == SOURCE_SCALE
    denominator = joint['integer_multiplier_of_grade3_residual']
    assert denominator == guard['joint_solution_denominator']
    bindings = [Path(__file__), JOINT, GUARD, GRADE3, SELECTED]
    defect, defect_rows = load(DEFECT, bindings)
    assert defect['selected_grade4_restriction_matches_prior']
    scale = PRIOR_SCALE*SOURCE_SCALE*denominator
    out = defaultdict(lambda: [0, 0])
    original_keys = set()
    for a, alpha, mask, re, im in defect_rows:
        key = (a, alpha, mask)
        original_keys.add(key)
        out[key] = [scale*re, scale*im]
    del defect_rows
    assert len(original_keys) == defect['full_grade4_nonzero_target_keys']
    stats = []
    for start, stop in GROUPS:
        path = BASE/f'coupled_vector_320_t4_s1_grade4_joint_k4_84n_{start}_{stop}_full_v1.json'
        receipt, rows = load(path, bindings)
        assert receipt['k'] == 4 and receipt['branch'] == '84n'
        assert receipt['group'] == [start, stop]
        assert receipt['integer_scale_of_joint_solution'] == SOURCE_SCALE
        assert receipt['joint_solution_denominator'] == denominator
        assert receipt['selected_grade4_restriction_matches_prior']
        for a, alpha, mask, re, im in rows:
            slot = out[a, alpha, mask]
            slot[0] += re
            slot[1] += im
        stats.append({'group': [start, stop],
                      'source_terms': receipt['source_terms'],
                      'forward_records': receipt['forward_records'],
                      'image_keys': receipt['nonzero_full_grade4_image_keys']})
        del rows
        print('group', start, stop, 'visited', len(out), flush=True)
    original_nonzero = sum(bool(out[key][0] or out[key][1])
                           for key in original_keys)
    residual = [[a, alpha, mask, re, im]
                for (a, alpha, mask), (re, im) in sorted(out.items())
                if re or im]
    with PAYLOAD.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(json.dumps({'schema': 'coupled-vector-320-t4-s1-grade4-joint-full-reduce-payload-v1',
                                 'rows': residual}, separators=(',', ':')).encode())
    report = {
        'schema': 'coupled-vector-320-t4-s1-grade4-joint-full-reduce-v1',
        'passed': True,
        'integer_multiplier_of_initial_defect': scale,
        'groups': len(GROUPS),
        'source_terms': sum(x['source_terms'] for x in stats),
        'forward_records': sum(x['forward_records'] for x in stats),
        'original_nonzero_full_grade4_rows': len(original_keys),
        'original_full_residual_nonzero': original_nonzero,
        'visited_full_grade4_target_keys': len(out),
        'nonzero_full_grade4_residual_keys': len(residual),
        'full_grade4_zero': not residual,
        'first_nonzero': residual[:8],
        'stats': stats,
        'payload': str(PAYLOAD.relative_to(ROOT)),
        'payload_sha256': sha(PAYLOAD),
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': 'Exact full projected grade-four test for one fixed cubic representative and correction choice. Only zero certifies equality. Lower-k corrections cannot contribute to grade four because a charge does not increase radical degree. Other fourth coefficients, source constraints and irreducibility remain open.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)),
                      'sha256': sha(OUT), 'zero': not residual,
                      'nonzero': len(residual), 'visited': len(out)}), flush=True)


if __name__ == '__main__':
    main()
