#!/usr/bin/env python3
"""Exact fit or supported dual for a completed k5/k6 grade-five screen."""

import argparse
import gzip
import hashlib
import json
import sys
from fractions import Fraction
from math import gcd, lcm
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_t4_s2_on_s1_channel_screen_v1 as prior

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
RESIDUAL = BASE / 'coupled_vector_320_t4_s2_joint79_fresh_grade5_full_residual_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def image(rows):
    return {tuple(row[:3]): (row[3], row[4]) for row in rows
            if row[3] or row[4]}


def at(column, row):
    return column.get(tuple(row[:3]), (0, 0))[row[3]]


def load_images(screen):
    columns = {}
    scales = {}
    bindings = set()
    wanted = set(screen['column_labels'])
    for filename in screen['bindings']:
        path = ROOT / filename
        if not path.name.endswith('.json') or path == RESIDUAL:
            continue
        if '_fresh_grade5_old_k' not in path.name and '_fresh_grade5_vector_k' not in path.name:
            continue
        if '_screen_' in path.name:
            continue
        receipt = json.loads(path.read_text())
        if 'payload' not in receipt or 'columns' not in receipt and 'copies' not in receipt:
            continue
        assert sha(path) == screen['bindings'][filename]
        payload = ROOT / receipt['payload']
        assert sha(payload) == receipt['payload_sha256']
        assert sha(payload) == screen['bindings'][str(payload.relative_to(ROOT))]
        bindings.update((path, payload))
        with gzip.open(payload, 'rt') as handle:
            items = json.load(handle)['columns']
        if 'old_k6_' in path.name or 'old_k5_' in path.name:
            branch = receipt['branch']
            k = 6 if 'old_k6_' in path.name else 5
            for item in items:
                label = f'old_k{k}_{branch}_copy{item["copy"]}'
                if label in wanted:
                    assert label not in columns
                    columns[label] = image(item['rows'])
                    scales[label] = item['integer_source_scale']
        else:
            k = 6 if 'vector_k6_' in path.name else 5
            kind = 'scalar' if 'scalar' in path.name else 'vector9'
            for item in items:
                label = f'vector_k{k}_{kind}_copy{item["copy"]}'
                if kind == 'scalar':
                    label += f'_leg{item["null_leg"]}'
                if label in wanted:
                    assert label not in columns
                    columns[label] = image(item['rows'])
                    scales[label] = item.get('integer_source_scale', 1)
    assert set(columns) == wanted
    assert [scales[label] for label in screen['column_labels']] == screen['source_scales']
    return [columns[label] for label in screen['column_labels']], bindings


def independent_rows(matrix, prime):
    pivots = []
    basis = []
    chosen = []
    for j, row in enumerate(matrix):
        work = [value % prime for value in row]
        for pivot, old in zip(pivots, basis):
            factor = work[pivot]
            if factor:
                work = [(x - factor*y) % prime for x, y in zip(work, old)]
        pivot = next((i for i, value in enumerate(work) if value), None)
        if pivot is None:
            continue
        inverse = pow(work[pivot], -1, prime)
        work = [(value*inverse) % prime for value in work]
        slot = next((i for i, old in enumerate(pivots) if old > pivot), len(pivots))
        pivots.insert(slot, pivot)
        basis.insert(slot, work)
        chosen.append(j)
    return chosen


def primitive(values):
    common = lcm(*(value.denominator for value in values))
    result = [value.numerator*(common//value.denominator) for value in values]
    divisor = 0
    for value in result:
        divisor = gcd(divisor, abs(value))
    assert divisor
    return [value//divisor for value in result]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('screen', type=Path)
    args = parser.parse_args()
    screen_path = args.screen if args.screen.is_absolute() else ROOT / args.screen
    screen = json.loads(screen_path.read_text())
    assert screen['passed'] and screen['schema'] == (
        'coupled-vector-320-t4-s2-fresh-grade5-k56-combined-screen-v1')
    columns, bindings = load_images(screen)
    residual = json.loads(RESIDUAL.read_text())
    assert residual['passed'] and len(residual['residual_rows']) == 96
    baseline = image(residual['residual_rows'])
    assert len(baseline) == 96
    bindings.update((Path(__file__), Path(prior.__file__),
                     Path(prior.exact.__file__), RESIDUAL, screen_path))
    ranks = screen['ranks_image_augmented']
    assert ranks['65521'] == ranks['65537']
    rank, augmented = ranks['65521']
    indices = screen['modular_independent_indices']
    rows = screen['modular_minor_rows']
    assert len(indices) == rank and len(rows) == augmented
    chosen = [columns[index] for index in indices]
    all_rows = [[at(column, row) for column in chosen] for row in rows]
    report = {
        'schema': 'coupled-vector-320-t4-s2-fresh-grade5-k56-exact-gate-v1',
        'passed': True,
        'screen': str(screen_path.relative_to(ROOT)),
        'image_rank_modular': rank,
        'augmented_rank_modular': augmented,
        'target_keys': 96,
    }
    if rank == augmented:
        coefficients = prior.exact.solve(all_rows,
                                         [-at(baseline, row) for row in rows])
        common = lcm(*(value.denominator for value in coefficients))
        nonzero = []
        for key in baseline:
            for part in (0, 1):
                value = common*baseline[key][part]
                value += sum(coeff.numerator*(common//coeff.denominator)
                             * column.get(key, (0, 0))[part]
                             for coeff, column in zip(coefficients, chosen))
                if value:
                    nonzero.append([*key, part, value])
        report.update({
            'mode': 'exact_fit', 'exact_zero': not nonzero,
            'nonzero_components': len(nonzero), 'first_nonzero': nonzero[:8],
            'common_integer_multiplier': common,
            'terms': [{'label': screen['column_labels'][index],
                       'source_scale': screen['source_scales'][index],
                       'coefficient': [value.numerator, value.denominator]}
                      for index, value in zip(indices, coefficients) if value],
        })
    elif augmented == rank + 1:
        selected = independent_rows(all_rows, 65521)
        assert len(selected) == rank
        extra = next(i for i in range(len(rows)) if i not in set(selected))
        matrix = [[all_rows[i][j] for i in selected] for j in range(rank)]
        rhs = [-all_rows[extra][j] for j in range(rank)]
        left = prior.exact.solve(matrix, rhs)
        dual = [Fraction(0)]*len(rows)
        for i, value in zip(selected, left):
            dual[i] = value
        dual[extra] = Fraction(1)
        weights = primitive(dual)
        all_image_values = [sum(weight*at(column, row)
                                for weight, row in zip(weights, rows))
                            for column in columns]
        reading = sum(weight*at(baseline, row)
                      for weight, row in zip(weights, rows))
        report.update({
            'mode': 'exact_dual',
            'all_columns_annihilated': all(value == 0 for value in all_image_values),
            'nonzero_image_values': sum(value != 0 for value in all_image_values),
            'first_nonzero_image_value': next((value for value in all_image_values if value), None),
            'dual_rows': [[*row, weight] for row, weight in zip(rows, weights) if weight],
            'defect_reading': reading,
            'exact_exclusion': all(value == 0 for value in all_image_values) and reading != 0,
        })
    else:
        raise AssertionError((rank, augmented))
    report['bindings'] = {str(path.relative_to(ROOT)): sha(path) for path in bindings}
    report['boundary'] = ('Only the named source columns on the 96 fresh grade-five '
                          'coordinates. A fit still needs lower-grade guards, '
                          'remaining selected rows, full target, and physical gates. '
                          'A dual excludes only the named columns on this slice.')
    out = BASE / f'{screen_path.stem}_exact_gate_v1.json'
    assert not out.exists()
    out.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(out.relative_to(ROOT)), 'sha256': sha(out),
                      'mode': report['mode'],
                      'exact_zero': report.get('exact_zero'),
                      'exact_exclusion': report.get('exact_exclusion')}), flush=True)


if __name__ == '__main__':
    main()
