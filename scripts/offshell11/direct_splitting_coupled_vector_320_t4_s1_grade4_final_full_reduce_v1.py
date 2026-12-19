#!/usr/bin/env python3
"""Exact full projected fourth-grade reduction for the fixed candidate."""

import gzip
import hashlib
import json
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
SOLUTION = BASE/'coupled_vector_320_t4_s1_grade1234_exact_selected_candidate_v1.json'
BASELINE = BASE/'coupled_vector_320_t4_s1_grade4_joint_selected_reduce_v1.json'
DEFECT = BASE/'coupled_vector_320_t4_s1_grade4_full_defect_v1.json'
GRADE3 = BASE/'coupled_vector_320_t4_s1_grade3_new_candidate_full_reduce_v1.json'
SELECTED = BASE/'coupled_vector_320_t4_s1_grade4_new_candidate_selected_reduce_v1.json'
GROUPS = ((4, '84n', 0, 3), (4, '84n', 3, 8),
          (4, '84n', 8, 12), (4, '84n', 12, 16),
          (4, '84n', 16, 20), (4, '84n', 20, 24),
          (4, '84n', 24, 28), (4, '84n', 28, 32),
          (4, 'vector_scalar', 0, 1), (4, 'vector_scalar', 1, 2))
OUT = BASE/'coupled_vector_320_t4_s1_grade4_final_full_reduce_v1.json'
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
    baseline = json.loads(BASELINE.read_text())
    grade3 = json.loads(GRADE3.read_text())
    selected = json.loads(SELECTED.read_text())
    assert solution['passed'] and grade3['passed'] and grade3['full_grade3_zero']
    assert selected['passed'] and selected['selected_grade4_zero']
    common = solution['common_integer_multiplier']
    scale = baseline['integer_multiplier_of_initial_selected_defect']
    bindings = {Path(__file__), SOLUTION, BASELINE, GRADE3, SELECTED}
    defect, rows = load_rows(DEFECT, bindings)
    assert defect['selected_grade4_restriction_matches_prior']
    out = defaultdict(lambda: [0, 0])
    initial_keys = set()
    for a, alpha, mask, re, im in rows:
        key = (a, alpha, mask)
        initial_keys.add(key)
        out[key] = [common*scale*re, common*scale*im]
    assert len(initial_keys) == defect['full_grade4_nonzero_target_keys']
    del rows
    stats = []
    for k, branch, start, stop in GROUPS:
        stem = (f'coupled_vector_320_t4_s1_grade4_final_'
                f'k{k}_{branch}_{start}_{stop}_full_v1')
        receipt, image = load_rows(BASE/f'{stem}.json', bindings)
        assert receipt['k'] == k and receipt['branch'] == branch
        assert receipt['group'] == [start, stop]
        assert receipt['integer_source_multiplier'] == common
        assert len(image) == receipt['nonzero_full_grade4_image_keys']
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
        del image
    residual = [[a, alpha, mask, re, im]
                for (a, alpha, mask), (re, im) in sorted(out.items()) if re or im]
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import direct_splitting_fourform330_d1_320_theta6_image as sextic
    selected_nonzero = sum(sextic.selected(*row[:3]) for row in residual)
    assert selected_nonzero == 0, 'full replay disagrees with selected guard'
    with PAYLOAD.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(json.dumps({'schema': 'coupled-vector-320-t4-s1-grade4-final-full-reduce-payload-v1',
                                 'rows': residual}, separators=(',', ':')).encode())
    report = {
        'schema': 'coupled-vector-320-t4-s1-grade4-final-full-reduce-v1',
        'passed': not residual, 'full_grade4_zero': not residual,
        'integer_source_multiplier': common,
        'integer_multiplier_of_initial_defect': scale,
        'initial_full_grade4_nonzero_keys': len(initial_keys),
        'visited_full_grade4_target_keys': len(out),
        'nonzero_full_grade4_residual_keys': len(residual),
        'nonzero_selected_grade4_rows': selected_nonzero,
        'first_nonzero': residual[:8], 'groups': stats,
        'source_terms': sum(item['source_terms'] for item in stats),
        'forward_records': sum(item['forward_records'] for item in stats),
        'payload': str(PAYLOAD.relative_to(ROOT)),
        'payload_sha256': sha(PAYLOAD),
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': 'Exact full projected grade-four equation for one fixed cubic representative. A zero result closes this grade only; other mixed fourth coefficients, source constraints and irreducibility remain open.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)),
                      'sha256': sha(OUT), 'full_zero': not residual,
                      'nonzero': len(residual), 'visited': len(out)}), flush=True)


if __name__ == '__main__':
    main()
