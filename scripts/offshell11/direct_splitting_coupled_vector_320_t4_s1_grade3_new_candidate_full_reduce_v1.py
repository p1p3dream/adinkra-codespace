#!/usr/bin/env python3
"""Reduce the new correction's exact full grade-three group images."""

import gzip
import hashlib
import json
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_t4_s1_grade2_old_k3_probe_v1 as probe

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
SOLUTION = BASE/'coupled_vector_320_t4_s1_grade1234_exact_selected_candidate_v1.json'
GRADE1 = BASE/'coupled_vector_320_t4_s1_grade1_new_candidate_full_guard_v1.json'
GRADE2 = BASE/'coupled_vector_320_t4_s1_grade2_new_candidate_full_guard_v1.json'
BASELINE = BASE/'coupled_vector_320_t4_s1_grade3_joint_full_reduce_v1.json'
HOLDOUT = BASE/'coupled_vector_320_t4_s1_grade3_new_candidate_holdout_v1.json'
GROUPS = ((3, '36', 0, 15),
          (3, '126', 0, 5), (3, '126', 5, 10), (3, '126', 10, 15),
          (3, '126', 15, 20), (3, '126', 20, 23),
          (4, '84n', 0, 3), (4, '84n', 3, 8), (4, '84n', 8, 12),
          (4, '84n', 12, 16), (4, '84n', 16, 20),
          (4, '84n', 20, 24), (4, '84n', 24, 28),
          (4, 'vector_scalar', 0, 1), (4, 'vector_scalar', 1, 2))
OUT = BASE/'coupled_vector_320_t4_s1_grade3_new_candidate_full_reduce_v1.json'
PAYLOAD = OUT.with_suffix('.json.gz')


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    if OUT.exists():
        report = json.loads(OUT.read_text())
        assert PAYLOAD.exists() and sha(PAYLOAD) == report['payload_sha256']
        print(json.dumps({'receipt': str(OUT.relative_to(ROOT)),
                          'sha256': sha(OUT), 'already_sealed': True,
                          'full_zero': report['full_grade3_zero']}), flush=True)
        return
    assert not PAYLOAD.exists()
    solution = json.loads(SOLUTION.read_text())
    grade1 = json.loads(GRADE1.read_text())
    grade2 = json.loads(GRADE2.read_text())
    baseline = json.loads(BASELINE.read_text())
    holdout = json.loads(HOLDOUT.read_text())
    assert solution['passed'] and grade1['passed'] and grade1['full_grade1_zero']
    assert grade2['passed'] and grade2['full_grade2_zero']
    assert baseline['passed'] and baseline['full_grade3_zero']
    assert holdout['passed'] and holdout['holdout_grade3_zero']
    common = solution['common_integer_multiplier']
    bindings = {Path(__file__), SOLUTION, GRADE1, GRADE2, BASELINE,
                HOLDOUT, Path(probe.__file__)}
    out = defaultdict(lambda: [0, 0])
    stats = []
    for k, branch, start, stop in GROUPS:
        stem = (f'coupled_vector_320_t4_s1_grade3_new_candidate_'
                f'k{k}_{branch}_{start}_{stop}_full_v1')
        path = BASE/f'{stem}.json'
        receipt = json.loads(path.read_text())
        assert receipt['passed'] and receipt['k'] == k
        assert receipt['branch'] == branch and receipt['group'] == [start, stop]
        assert receipt['integer_source_multiplier'] == common
        payload = ROOT/receipt['payload']
        assert sha(payload) == receipt['payload_sha256']
        bindings.update((path, payload))
        with gzip.open(payload, 'rt') as handle:
            rows = json.load(handle)['rows']
        assert len(rows) == receipt['nonzero_full_grade3_image_keys']
        for a, alpha, mask, re, im in rows:
            slot = out[a, alpha, mask]
            slot[0] += re
            slot[1] += im
        stats.append({'k': k, 'branch': branch, 'group': [start, stop],
                      'source_terms': receipt['source_terms'],
                      'source_keys': receipt['source_keys'],
                      'forward_records': receipt['forward_records'],
                      'nonzero_image_keys': len(rows)})
        print('GROUP', k, branch, start, stop, 'visited', len(out), flush=True)
        del rows
    residual = [[a, alpha, mask, re, im]
                for (a, alpha, mask), (re, im) in sorted(out.items()) if re or im]
    selected_nonzero = sum(probe.probe_selected(*row[:3]) for row in residual)
    with PAYLOAD.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(json.dumps({'schema': 'coupled-vector-320-t4-s1-grade3-new-candidate-full-reduce-payload-v1',
                                 'rows': residual}, separators=(',', ':')).encode())
    report = {
        'schema': 'coupled-vector-320-t4-s1-grade3-new-candidate-full-reduce-v1',
        'passed': not residual, 'full_grade3_zero': not residual,
        'integer_source_multiplier': common, 'groups': stats,
        'source_terms': sum(item['source_terms'] for item in stats),
        'source_keys': sum(item['source_keys'] for item in stats),
        'forward_records': sum(item['forward_records'] for item in stats),
        'visited_full_grade3_target_keys': len(out),
        'nonzero_full_grade3_residual_keys': len(residual),
        'nonzero_selected_grade3_rows': selected_nonzero,
        'first_nonzero': residual[:8],
        'payload': str(PAYLOAD.relative_to(ROOT)),
        'payload_sha256': sha(PAYLOAD),
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': 'Full projected grade-three perturbation of the previously certified correction. Only a zero residual, together with the baseline and lower-grade guards, closes grade three. Grade four and irreducibility remain open.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)),
                      'sha256': sha(OUT), 'full_zero': not residual,
                      'nonzero': len(residual), 'visited': len(out)}), flush=True)


if __name__ == '__main__':
    main()
