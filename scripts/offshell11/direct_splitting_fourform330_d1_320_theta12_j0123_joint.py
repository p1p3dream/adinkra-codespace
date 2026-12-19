#!/usr/bin/env python3
"""Exact necessary j0..3 correction membership for the 42-term source."""

from fractions import Fraction
from hashlib import sha256
import argparse
import json
from pathlib import Path

ROOT = Path('results/direct_splitting_fourform330_d1_20261031')


def read(name):
    path = ROOT / name
    return json.loads(path.read_text()), sha256(path.read_bytes()).hexdigest()


def q(pair):
    return Fraction(*pair)


def put(vector, row, pair, weight):
    vector[2 * row] += weight * q(pair[0])
    vector[2 * row + 1] += weight * q(pair[1])


def insert(basis, vector, representation):
    vector = dict((i, value) for i, value in enumerate(vector) if value)
    representation = dict(representation)
    for pivot, old_vector, old_representation in basis:
        if pivot not in vector:
            continue
        scale = vector[pivot]
        for row, value in old_vector.items():
            updated = vector.get(row, 0) - scale * value
            if updated:
                vector[row] = updated
            else:
                vector.pop(row, None)
        for label, value in old_representation.items():
            updated = representation.get(label, 0) - scale * value
            if updated:
                representation[label] = updated
            else:
                representation.pop(label, None)
    if not vector:
        return False, representation
    pivot = min(vector)
    scale = vector[pivot]
    vector = {i: value / scale for i, value in vector.items()}
    representation = {i: value / scale for i, value in representation.items()}
    basis.append((pivot, vector, representation))
    basis.sort(key=lambda entry: entry[0])
    return True, None


def separator(basis, defect, columns):
    residual = {i: value for i, value in enumerate(defect) if value}
    for pivot, vector, _ in basis:
        scale = residual.get(pivot, 0)
        if not scale:
            continue
        for row, value in vector.items():
            updated = residual.get(row, 0) - scale * value
            if updated:
                residual[row] = updated
            else:
                residual.pop(row, None)
    if not residual:
        return None
    row = min(residual)
    dual = {row: Fraction(1)}
    for pivot, vector, _ in reversed(basis):
        value = sum(dual.get(i, 0) * entry for i, entry in vector.items())
        updated = dual.get(pivot, 0) - value
        if updated:
            dual[pivot] = updated
        else:
            dual.pop(pivot, None)
    assert all(sum(dual.get(i, 0) * value for i, value in enumerate(col)) == 0
               for col in columns)
    response = sum(dual.get(i, 0) * value for i, value in enumerate(defect))
    assert response == residual[row] and response != 0
    return row, dual, response


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--k4', nargs='*', choices=('36', '84p', '84n', '126'), default=[])
    args = parser.parse_args()
    old, old_sha = read('theta12_necessary_j012_rank.json')
    leading, lead_sha = read('theta10_scalar_j01_rowspace.json')
    bindings = {
        str(ROOT / 'theta12_necessary_j012_rank.json'): old_sha,
        str(ROOT / 'theta10_scalar_j01_rowspace.json'): lead_sha,
    }
    source = {tuple(leading['source_labels'][index]): Fraction(n, d)
              for index, n, d in leading['scalar_j1_normalized_kernel_witness']['support']}
    assert len(source) == 42
    target_rows = 48 + 68
    j3_defect = [Fraction(0) for _ in range(2 * target_rows)]
    for (degree, external, branch, copy), weight in source.items():
        if degree != 3:
            continue
        for target, offset in [('16', 0), ('128', 48)]:
            name = f'theta10_momentum_pullback_k3_{branch}_j3_{target}.json'
            data, digest = read(name)
            bindings[str(ROOT / name)] = digest
            values = data['projected_momentum_values_rational_pairs'][copy]
            for row, pair in enumerate(values):
                put(j3_defect, offset + row, pair, weight)

    low_rows = [[q(pair) for pair in row] for row in old['matrix_rows']]
    low_defect = [Fraction(0) for _ in low_rows]
    row_index = {tuple(label): i for i, label in enumerate(old['target_row_labels'])}
    for (degree, external, branch, copy), weight in source.items():
        if degree > 2:
            continue
        for target in ['16', '128']:
            name = f'theta10_momentum_pullback_k{degree}_{branch}_j{degree}_{target}.json'
            path = ROOT / name
            if not path.exists():
                continue
            data, digest = read(name)
            bindings[str(path)] = digest
            values = data['projected_momentum_values_rational_pairs'][copy]
            for row, pair in enumerate(values):
                low_defect[row_index[(degree, target, row, 're')]] += weight * q(pair[0])
                low_defect[row_index[(degree, target, row, 'im')]] += weight * q(pair[1])
    columns = []
    labels = [tuple(label) for label in old['source_labels']]
    assert len(labels) == 120
    for col, label in enumerate(labels):
        columns.append([row[col] for row in low_rows] + [Fraction(0)] * (2 * target_rows))
    column_index = {label: i for i, label in enumerate(labels)}
    for branch, external, copies in [('36', '36', 15), ('84p', '84', 20),
                                     ('84n', '84', 20), ('126', '126', 23)]:
        sectors = {}
        for target in ['16', '128']:
            name = f'theta12_adjoint_k3_{branch}_j3_{target}.json'
            data, digest = read(name)
            assert data['copies'] == list(range(copies))
            sectors[target] = data['projected_d0_values_rational_pairs']
            bindings[str(ROOT / name)] = digest
        for copy in range(copies):
            column = columns[column_index[(3, external, branch, copy)]]
            for target, offset in [('16', 0), ('128', 48)]:
                for row, pair in enumerate(sectors[target][copy]):
                    put_slice = len(low_rows) + 2 * (offset + row)
                    column[put_slice] = q(pair[0])
                    column[put_slice + 1] = q(pair[1])
    assert len(columns) == 120 and len(labels) == 120
    for branch in args.k4:
        external = '84' if branch.startswith('84') else branch
        highest_name = f'theta12_source_highest_fast_k4_{external}.json'
        highest, digest = read(highest_name)
        bindings[str(ROOT / highest_name)] = digest
        count = highest['multiplicity']
        sectors = {}
        for target in ['16', '128']:
            name = f'theta12_adjoint_k4_{branch}_j3_{target}.json'
            data, digest = read(name)
            assert data['copies'] == list(range(count))
            sectors[target] = data['projected_d0_values_rational_pairs']
            bindings[str(ROOT / name)] = digest
        for copy in range(count):
            column = [Fraction(0)] * (len(low_rows) + 2 * target_rows)
            for target, offset in [('16', 0), ('128', 48)]:
                for row, pair in enumerate(sectors[target][copy]):
                    location = len(low_rows) + 2 * (offset + row)
                    column[location] = q(pair[0])
                    column[location + 1] = q(pair[1])
            columns.append(column)
            labels.append((4, external, branch, copy))
    defect = low_defect + j3_defect
    basis = []
    for i, column in enumerate(columns):
        insert(basis, column, {i: Fraction(1)})
    rank = len(basis)
    dual = separator(basis, defect, columns)
    independent, relation = insert(basis, defect, {-1: Fraction(1)})
    assert independent == (dual is not None)
    out = {
        'schema': 'theta12_j0123_42term_joint_v2',
        'passed': True,
        'boundary': 'Complete invariant j0..3 correction span for listed k4 branches. Missing k4 branches could still cancel a nonzero residual. A dependent defect does not prove full theta11 equality: j4 spill and full physical lift remain open.',
        'bindings': bindings,
        'source_labels': labels,
        'target_real_rows': len(defect),
        'rank': rank,
        'augmented_rank': rank + int(independent),
        'defect_nonzero_rows': [[i, [v.numerator, v.denominator]]
                                for i, v in enumerate(defect) if v],
        'relation': None if independent else [[i, [v.numerator, v.denominator]]
                                             for i, v in sorted(relation.items())],
        'first_augmented_pivot': dual[0] if dual else None,
        'separator': None if dual is None else {
            'rows': [[i, [value.numerator, value.denominator]]
                     for i, value in sorted(dual[1].items())],
            'defect_response': [dual[2].numerator, dual[2].denominator],
            'all_source_columns_zero': True,
        },
    }
    suffix = 'base' if not args.k4 else '_'.join(args.k4)
    path = ROOT / f'theta12_j0123_42term_joint_{suffix}.json'
    path.write_text(json.dumps(out, sort_keys=True, indent=2) + '\n')
    print(path, sha256(path.read_bytes()).hexdigest(), rank, rank + int(independent))


if __name__ == '__main__':
    main()
