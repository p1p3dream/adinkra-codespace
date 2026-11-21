#!/usr/bin/env python3
"""Exact fit or dual for an incremental two-grade image screen."""

import argparse
import gzip
import hashlib
import json
import sys
from fractions import Fraction
from math import lcm
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_t4_s2_fresh_grade5_k56_exact_gate_v1 as gate
import direct_splitting_coupled_vector_320_t4_s2_joint_grade45_incremental_v1 as incremental
import direct_splitting_coupled_vector_320_t4_s2_on_s1_channel_screen_v1 as prior

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def image(rows):
    return {tuple(row[:3]): (row[3], row[4]) for row in rows
            if row[3] or row[4]}


def read_columns(screen):
    bindings = set()
    by_label = {}
    for filename, expected in screen['bindings'].items():
        path = ROOT / filename
        name = path.name
        if not name.endswith('.json') or '_screen_' in name:
            continue
        if not ('fresh_grade5_old_k' in name or 'grade4_holdout_old_k' in name
                or 'fresh_grade5_vector_k' in name or 'grade4_holdout_vector9_k5' in name):
            continue
        assert sha(path) == expected
        receipt = json.loads(path.read_text())
        if 'payload' not in receipt:
            continue
        payload = ROOT / receipt['payload']
        assert sha(payload) == receipt['payload_sha256']
        assert sha(payload) == screen['bindings'][str(payload.relative_to(ROOT))]
        bindings.update((path, payload))
        with gzip.open(payload, 'rt') as handle:
            items = json.load(handle)['columns']
        grade = 4 if 'grade4_holdout' in name else 5
        if 'old_k5_' in name or 'old_k6_' in name:
            k = 5 if 'old_k5_' in name else 6
            branch = receipt['branch']
            for item in items:
                label = f'old_k{k}_{branch}_copy{item["copy"]}'
                slot = by_label.setdefault(label, {})
                assert grade not in slot
                slot[grade] = (item['integer_source_scale'], image(item['rows']))
        elif 'vector9_k5' in name or 'vector_k5_vector9' in name:
            for item in items:
                label = f'vector_k5_vector9_copy{item["copy"]}'
                slot = by_label.setdefault(label, {})
                assert grade not in slot
                slot[grade] = (item['integer_source_scale'], image(item['rows']))
        else:
            kind = 'scalar' if 'scalar' in name else 'vector9'
            for item in items:
                label = f'vector_k6_{kind}_copy{item["copy"]}'
                if kind == 'scalar':
                    label += f'_leg{item["null_leg"]}'
                slot = by_label.setdefault(label, {})
                assert grade not in slot
                slot[grade] = (item.get('integer_source_scale', 1), image(item['rows']))
    columns = []
    for label, scale in zip(screen['column_labels'], screen['source_scales']):
        slot = by_label[label]
        assert 5 in slot and slot[5][0] == scale
        if label.startswith(('old_k5_', 'vector_k5_')):
            assert 4 in slot and slot[4][0] == scale
        column4 = slot.get(4, (scale, {}))[1]
        assert not set(column4) & set(slot[5][1])
        columns.append(column4 | slot[5][1])
    return columns, bindings


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('screen', type=Path)
    args = parser.parse_args()
    path = args.screen if args.screen.is_absolute() else ROOT / args.screen
    screen = json.loads(path.read_text())
    assert screen['passed'] and screen['schema'] == (
        'coupled-vector-320-t4-s2-joint-grade45-incremental-v2')
    ranks = screen['ranks_image_augmented']
    assert ranks['65521'] == ranks['65537']
    rank, augmented = ranks['65521']
    columns, bindings = read_columns(screen)
    assert len(columns) == screen['columns']
    residual = json.loads(incremental.GRADE5.read_text())
    baseline = image(residual['residual_rows'])
    assert len(baseline) == 96
    bindings.update((Path(__file__), Path(gate.__file__), Path(incremental.__file__),
                     Path(prior.__file__), Path(prior.exact.__file__),
                     path, incremental.GRADE4, incremental.GRADE5))
    indices = screen['modular_independent_indices']
    rows = screen['modular_minor_rows']
    assert len(indices) == rank and len(rows) == augmented
    selected = [columns[index] for index in indices]
    matrix = [[gate.at(column, row) for column in selected] for row in rows]
    report = {
        'schema': 'coupled-vector-320-t4-s2-joint-grade45-incremental-exact-v2',
        'passed': True,
        'screen': str(path.relative_to(ROOT)),
        'source_columns': len(columns),
        'modular_image_rank': rank,
        'modular_augmented_rank': augmented,
    }
    if rank == augmented:
        coefficients = prior.exact.solve(matrix,
                                         [-gate.at(baseline, row) for row in rows])
        common = lcm(*(value.denominator for value in coefficients))
        keys4 = {tuple(row[:3]) for row in json.loads(
            incremental.GRADE4.read_text())['residual_rows']}
        keys = keys4 | set(baseline)
        nonzero = []
        for key in sorted(keys):
            for part in (0, 1):
                value = common * baseline.get(key, (0, 0))[part]
                value += sum(coeff.numerator*(common//coeff.denominator)
                             * column.get(key, (0, 0))[part]
                             for coeff, column in zip(coefficients, selected))
                if value:
                    nonzero.append([*key, part, value])
        report.update({
            'mode': 'exact_fit',
            'exact_zero': not nonzero,
            'nonzero_components': len(nonzero),
            'first_nonzero': nonzero[:8],
            'common_integer_multiplier': common,
            'terms': [{'label': screen['column_labels'][index],
                       'source_scale': screen['source_scales'][index],
                       'coefficient': [coeff.numerator, coeff.denominator]}
                      for index, coeff in zip(indices, coefficients) if coeff],
        })
    elif augmented == rank + 1:
        chosen = gate.independent_rows(matrix, 65521)
        assert len(chosen) == rank
        extra = next(i for i in range(len(rows)) if i not in set(chosen))
        transpose = [[matrix[i][j] for i in chosen] for j in range(rank)]
        rhs = [-matrix[extra][j] for j in range(rank)]
        left = prior.exact.solve(transpose, rhs)
        dual = [Fraction(0)]*len(rows)
        for i, value in zip(chosen, left):
            dual[i] = value
        dual[extra] = Fraction(1)
        weights = gate.primitive(dual)
        readings = [sum(weight*gate.at(column, row)
                        for weight, row in zip(weights, rows))
                    for column in columns]
        defect_reading = sum(weight*gate.at(baseline, row)
                             for weight, row in zip(weights, rows))
        report.update({
            'mode': 'exact_dual',
            'dual_rows': [[*row, weight] for row, weight in zip(rows, weights)
                          if weight],
            'nonzero_column_readings': sum(bool(value) for value in readings),
            'defect_reading': defect_reading,
            'exact_exclusion': all(value == 0 for value in readings)
                               and defect_reading != 0,
        })
    else:
        raise AssertionError((rank, augmented))
    report['bindings'] = {str(item.relative_to(ROOT)): sha(item) for item in bindings}
    report['boundary'] = ('Only the named incremental k5/k6 images on 96 grade-four '
                          'and 96 grade-five rows. Missing source channels, '
                          'the larger original guard, other selected rows, full '
                          'target and physical constraints remain open.')
    out = BASE / f'{path.stem}_exact_v2.json'
    assert not out.exists()
    out.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(out.relative_to(ROOT)), 'sha256': sha(out),
                      'mode': report['mode'],
                      'exact_zero': report.get('exact_zero'),
                      'exact_exclusion': report.get('exact_exclusion')}), flush=True)


if __name__ == '__main__':
    main()
