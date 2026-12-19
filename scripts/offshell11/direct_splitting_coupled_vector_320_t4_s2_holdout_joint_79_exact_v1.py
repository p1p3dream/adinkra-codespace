#!/usr/bin/env python3
"""Exact 79-channel s2 repair attempt with the original test-domain guard."""

import gzip
import hashlib
import json
import sys
from collections import defaultdict
from math import lcm
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_t4_s2_on_s1_channel_screen_v1 as prior_screen

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
STEM = 'coupled_vector_320_t4_s2_grade4_holdout'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(path, dependencies):
    report = json.loads(path.read_text())
    assert report['passed']
    payload_path = ROOT / report['payload']
    assert sha(payload_path) == report['payload_sha256']
    dependencies.update((path, payload_path))
    with gzip.open(payload_path, 'rt') as handle:
        return report, json.load(handle)


def image(rows, multiplier=1):
    return {tuple(row[:3]): (multiplier * row[3], multiplier * row[4])
            for row in rows if row[3] or row[4]}


def join(left, right, holdout):
    assert not set(left) & set(right)
    assert not (set(left) | set(right)) & set(holdout)
    return left | right | holdout


def main():
    dependencies = {Path(__file__), Path(prior_screen.__file__)}
    residual_path = BASE / f'{STEM}_residual_v1.json'
    residual = json.loads(residual_path.read_text())
    assert residual['passed'] and len(residual['residual_rows']) == 96
    dependencies.add(residual_path)
    residual_image = image(residual['residual_rows'])
    assert len(residual_image) == 96
    holdout = {}
    for start, stop in ((0, 3), (3, 8), (8, 12), (12, 16), (16, 20),
                        (20, 24), (24, 28), (28, 32)):
        _, data = load(BASE / f'{STEM}_k4_84_84p_{start}_{stop}_v1.json', dependencies)
        for item in data['columns']:
            holdout['old_k4_84p', item['copy']] = (item['integer_source_scale'], image(item['rows']))
    _, data = load(BASE / f'{STEM}_vector9_k5_v1.json', dependencies)
    for item in data['columns']:
        holdout['vector_k5_vector9', item['copy']] = (item['integer_source_scale'], image(item['rows']))
    _, data = load(BASE / f'{STEM}_scalar_k4_v1.json', dependencies)
    for item in data['columns']:
        holdout['vector_k4_scalar', item['copy'], item['null_leg']] = (1, image(item['rows']))
    for branch, start, stop in (('36', 0, 1), ('36', 1, 4), ('126', 0, 1)):
        _, data = load(BASE / f'{STEM}_old_k5_{branch}_{start}_{stop}_v1.json', dependencies)
        for item in data['columns']:
            holdout[f'old_k5_{branch}', item['copy']] = (item['integer_source_scale'], image(item['rows']))
    for branch, groups in (('36', ((4, 8), (8, 12), (12, 16), (16, 20), (20, 24))),
                           ('126', ((1, 3), (3, 6)))):
        for start, stop in groups:
            _, data = load(BASE / f'{STEM}_old_k5_{branch}_{start}_{stop}_v1.json', dependencies)
            for item in data['columns']:
                holdout[f'old_k5_{branch}', item['copy']] = (item['integer_source_scale'], image(item['rows']))
    assert len(holdout) == 79
    grade3 = {}
    for path in sorted(BASE.glob('coupled_vector_320_t4_s1_grade3_old_k4_84_*_probe_v1.json')):
        _, data = load(path, dependencies)
        for item in data['columns']:
            if item['branch'] == '84p':
                grade3[item['copy']] = image(item['rows'])
    assert set(grade3) == set(range(32))
    columns, labels = [], []
    for copy in range(32):
        receipt, data = load(BASE / f'coupled_vector_320_t4_s1_k4_old_84p_copy{copy}_targeted4_v1.json', dependencies)
        scale, on_holdout = holdout['old_k4_84p', copy]
        assert receipt['integer_source_scale'] == scale
        columns.append(join({key: (scale * pair[0], scale * pair[1])
                             for key, pair in grade3[copy].items()},
                            image(data['rows']), on_holdout))
        labels.append(f'old_k4_84p_copy{copy}')
    _, scalar_data = load(BASE / 'coupled_vector_320_t4_s1_k4_scalar_targeted4_v1.json', dependencies)
    scalar4 = {(item['copy'], item['null_leg']): image(item['rows'])
               for item in scalar_data['columns']}
    for copy in range(2):
        for leg in (0, 1):
            receipt, data = load(BASE / f'coupled_vector_320_t4_s1_vector_k4_scalar_copy{copy}_leg{leg}_targeted3_v1.json', dependencies)
            scale, on_holdout = holdout['vector_k4_scalar', copy, leg]
            assert scale == receipt['integer_source_scale'] == 1
            columns.append(join(image(data['rows']), scalar4[copy, leg], on_holdout))
            labels.append(f'vector_k4_scalar_copy{copy}_leg{leg}')
    for copy in range(13):
        receipt, data = load(BASE / f'coupled_vector_320_t4_s1_vector9_k5_copy{copy}_targeted4_v1.json', dependencies)
        scale, on_holdout = holdout['vector_k5_vector9', copy]
        assert scale == receipt['integer_source_scale']
        columns.append(join({}, image(data['rows']), on_holdout))
        labels.append(f'vector_k5_vector9_copy{copy}')
    for branch, copies in (('36', range(4)), ('126', range(1))):
        for copy in copies:
            receipt, data = load(BASE / f'coupled_vector_320_t4_s1_k5_old_{branch}_copy{copy}_targeted4_v1.json', dependencies)
            scale, on_holdout = holdout[f'old_k5_{branch}', copy]
            assert scale == receipt['integer_source_scale']
            columns.append(join({}, image(data['rows']), on_holdout))
            labels.append(f'old_k5_{branch}_copy{copy}')
    for branch, copies in (('36', range(4, 24)), ('126', range(1, 6))):
        for copy in copies:
            receipt, data = load(BASE / f'coupled_vector_320_t4_s1_k5_old_{branch}_copy{copy}_targeted4_v1.json', dependencies)
            scale, on_holdout = holdout[f'old_k5_{branch}', copy]
            assert scale == receipt['integer_source_scale']
            columns.append(join({}, image(data['rows']), on_holdout))
            labels.append(f'old_k5_{branch}_copy{copy}')
    assert len(columns) == len(labels) == 79
    results = {}
    first_screen = None
    for prime in (65521, 65537):
        screen = prior_screen.dense_rank(columns, residual_image, prime)
        results[str(prime)] = {key: screen[key] for key in
                               ('joint_image_rank', 'with_grade4_residual',
                                'coordinate_components')}
        assert screen['joint_image_rank'] == screen['with_grade4_residual'] == 65
        if prime == 65521:
            first_screen = screen
    chosen_indices = first_screen['independent_indices']
    pivot_rows = first_screen['minor_rows']
    assert len(chosen_indices) == len(pivot_rows) == 65
    chosen = [columns[i] for i in chosen_indices]
    matrix = [[column.get(tuple(row[:3]), (0, 0))[row[3]]
               for column in chosen] for row in pivot_rows]
    rhs = [-residual_image.get(tuple(row[:3]), (0, 0))[row[3]]
           for row in pivot_rows]
    print('EXACT SOLVE', len(matrix), flush=True)
    coefficients = prior_screen.exact.solve(matrix, rhs)
    common = lcm(*(value.denominator for value in coefficients))
    accumulator = defaultdict(lambda: [0, 0])
    for column, coefficient in zip(chosen, coefficients):
        if not coefficient:
            continue
        factor = coefficient.numerator * (common // coefficient.denominator)
        for key, pair in column.items():
            slot = accumulator[key]
            slot[0] += factor * pair[0]
            slot[1] += factor * pair[1]
    for key, pair in residual_image.items():
        slot = accumulator[key]
        slot[0] += common * pair[0]
        slot[1] += common * pair[1]
    nonzero = [(key, pair) for key, pair in accumulator.items() if pair[0] or pair[1]]
    terms = [{'label': labels[index],
              'coefficient': [coefficient.numerator, coefficient.denominator]}
             for index, coefficient in zip(chosen_indices, coefficients) if coefficient]
    print('EXACT VERIFY', len(nonzero), 'terms', len(terms), flush=True)
    report = {
        'schema': 'coupled-vector-320-t4-s2-grade4-holdout-joint-79-exact-v1',
        'passed': True, 'columns': labels,
        'ranks': results,
        'exact_guard_zero': not nonzero,
        'terms': terms,
        'common_integer_multiplier': common,
        'visited_coordinate_keys': len(accumulator),
        'nonzero_residual_keys': len(nonzero),
        'first_nonzero': [[*key, *pair] for key, pair in nonzero[:8]],
        'original_domain_guard': 'All available nonzero grade-three/four s1 test images of these 79 physical source channels are required to stay zero.',
        'holdout_target_keys': 96,
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in dependencies | {Path(prior_screen.exact.__file__)}},
        'boundary': 'Exact attempt on the original s1-derived test domain plus 96 s2 grade-four holdout keys, using only the named 79 channels. All other selected rows, full target, source constraints and irreducibility remain open.',
    }
    path = BASE / f'{STEM}_joint_79_exact_v1.json'
    assert not path.exists()
    path.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(path.relative_to(ROOT)), 'sha256': sha(path),
                      'ranks': results, 'exact_guard_zero': not nonzero,
                      'terms': len(terms)}))


if __name__ == '__main__':
    main()
