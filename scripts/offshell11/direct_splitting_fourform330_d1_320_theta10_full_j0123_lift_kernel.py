#!/usr/bin/env python3
"""Whole theta10 p0 kernel versus complete theta12 j0..3 correction image."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

BASE = Path('results/direct_splitting_fourform330_d1_20261031')


def load(name):
    path = BASE / name
    return json.loads(path.read_text()), sha256(path.read_bytes()).hexdigest()


def q(pair):
    return Fraction(*pair)


def row_insert(basis, row):
    work = {i: value for i, value in enumerate(row) if value}
    for pivot in sorted(basis):
        scale = work.get(pivot, 0)
        if not scale:
            continue
        for col, value in basis[pivot].items():
            updated = work.get(col, 0) - scale * value
            if updated:
                work[col] = updated
            else:
                work.pop(col, None)
    if not work:
        return False
    pivot = min(work)
    scale = work[pivot]
    basis[pivot] = {col: value / scale for col, value in work.items()}
    return True


def column_insert(basis, column, representation):
    work = {i: value for i, value in enumerate(column) if value}
    rep = dict(representation)
    for pivot, vector, prior_rep in basis:
        scale = work.get(pivot, 0)
        if not scale:
            continue
        for row, value in vector.items():
            updated = work.get(row, 0) - scale * value
            if updated:
                work[row] = updated
            else:
                work.pop(row, None)
        for label, value in prior_rep.items():
            updated = rep.get(label, 0) - scale * value
            if updated:
                rep[label] = updated
            else:
                rep.pop(label, None)
    if not work:
        return False, rep
    pivot = min(work)
    scale = work[pivot]
    basis.append((pivot,
                  {row: value / scale for row, value in work.items()},
                  {label: value / scale for label, value in rep.items()}))
    basis.sort(key=lambda item: item[0])
    return True, None


def main():
    prior, prior_sha = load('theta10_scalar_j01_rowspace.json')
    matrix, matrix_sha = load('theta12_necessary_j012_rank.json')
    joint, joint_sha = load('theta12_j0123_42term_joint_36_84p_84n_126.json')
    source_labels = [tuple(label) for label in prior['source_labels']]
    index = {label: col for col, label in enumerate(source_labels)}
    assert len(source_labels) == 650
    binding = {
        str(BASE / 'theta10_scalar_j01_rowspace.json'): prior_sha,
        str(BASE / 'theta12_necessary_j012_rank.json'): matrix_sha,
        str(BASE / 'theta12_j0123_42term_joint_36_84p_84n_126.json'): joint_sha,
    }

    # Complete p0 symbol rowspace and its 53-dimensional exact kernel.
    p0 = {}
    for j in range(10):
        for target in ['16', '128']:
            pair_name = (f'theta9_target_pair_j{j}_{target}_low.json'
                         if j < 3 or j > 5 else
                         f'theta9_pair_j{j}_{target}_sector_v2.json')
            if (j, target) == (3, '128') and not (BASE / pair_name).exists():
                pair_name = 'theta9_pair_j3_128.json'
            pair, digest = load(pair_name)
            binding[str(BASE / pair_name)] = digest
            dim = pair['paired_invariant_target_dimension']
            rows = [[Fraction(0) for _ in source_labels] for _ in range(2 * dim)]
            for k in (j, j + 1):
                for ext, branch in sorted({(e, b) for degree, e, b, copy in source_labels
                                           if degree == k}):
                    name = f'theta10_adjoint_k{k}_{branch}_j{j}_{target}.json'
                    data, digest = load(name)
                    binding[str(BASE / name)] = digest
                    for local, copy in enumerate(data['copies']):
                        col = index[(k, ext, branch, copy)]
                        for t, pair_value in enumerate(data['projected_d0_values_rational_pairs'][local]):
                            rows[2 * t][col] = q(pair_value[0])
                            rows[2 * t + 1][col] = q(pair_value[1])
            for row in rows:
                row_insert(p0, row)
    assert len(p0) == 597
    free = [i for i in range(650) if i not in p0]
    assert len(free) == 53
    kernel = []
    for free_col in free:
        vector = [Fraction(0) for _ in source_labels]
        vector[free_col] = 1
        for pivot in sorted(p0, reverse=True):
            vector[pivot] = -sum(value * vector[col] for col, value in p0[pivot].items()
                                 if col != pivot)
        assert all(sum(value * vector[col] for col, value in row.items()) == 0
                   for row in p0.values())
        kernel.append(vector)

    # Complete 249-channel correction map onto j0..3, in the same row ABI as
    # theta12_j0123_42term_joint_36_84p_84n_126.json.
    corr_labels = [tuple(label) for label in joint['source_labels']]
    assert len(corr_labels) == 249
    low_rows = [[q(value) for value in row] for row in matrix['matrix_rows']]
    assert len(low_rows) == 160 and all(len(row) == 120 for row in low_rows)
    correction = [[low_rows[row][col] if col < 120 else Fraction(0)
                   for row in range(160)] + [Fraction(0)] * 232
                  for col in range(249)]
    for col, (k, ext, branch, copy) in enumerate(corr_labels):
        if k not in (3, 4):
            continue
        for target, offset in [('16', 0), ('128', 48)]:
            name = f'theta12_adjoint_k{k}_{branch}_j3_{target}.json'
            data, digest = load(name)
            binding[str(BASE / name)] = digest
            values = data['projected_d0_values_rational_pairs'][copy]
            for t, pair in enumerate(values):
                correction[col][160 + 2 * (offset + t)] = q(pair[0])
                correction[col][160 + 2 * (offset + t) + 1] = q(pair[1])
    assert len(correction) == 249 and all(len(v) == 392 for v in correction)

    # Momentum on all 650 source labels, with k>3 structurally absent here.
    low_index = {tuple(label): row for row, label in enumerate(matrix['target_row_labels'])}
    momentum = [[Fraction(0)] * 392 for _ in source_labels]
    for k in range(4):
        for ext, branch in sorted({(e, b) for degree, e, b, copy in source_labels
                                   if degree == k}):
            for target in ['16', '128']:
                name = f'theta10_momentum_pullback_k{k}_{branch}_j{k}_{target}.json'
                if not (BASE / name).exists():
                    continue
                data, digest = load(name)
                binding[str(BASE / name)] = digest
                for local, copy in enumerate(data['copies']):
                    col = index[(k, ext, branch, copy)]
                    for t, pair in enumerate(data['projected_momentum_values_rational_pairs'][local]):
                        if k < 3:
                            momentum[col][low_index[(k, target, t, 're')]] = q(pair[0])
                            momentum[col][low_index[(k, target, t, 'im')]] = q(pair[1])
                        else:
                            offset = 0 if target == '16' else 48
                            momentum[col][160 + 2 * (offset + t)] = q(pair[0])
                            momentum[col][160 + 2 * (offset + t) + 1] = q(pair[1])
    kernel_momentum = []
    for vector in kernel:
        output = [Fraction(0)] * 392
        for col, weight in enumerate(vector):
            if not weight or source_labels[col][0] > 3:
                continue
            for row, value in enumerate(momentum[col]):
                if value:
                    output[row] += weight * value
        kernel_momentum.append(output)

    scalar1 = [Fraction(0)] * 650
    for col, value in prior['scalar_j1_nonzero_columns']:
        scalar1[col] = Fraction(value)
    scalar_kernel = [sum(a * b for a, b in zip(scalar1, vector)) for vector in kernel]
    fixed = [Fraction(0)] * 650
    for col, num, den in prior['scalar_j1_normalized_kernel_witness']['support']:
        fixed[col] = Fraction(num, den)
    assert sum(scalar1[col] * fixed[col] for col in range(650)) == 1
    recovered = [sum(fixed[free[t]] * kernel[t][col] for t in range(53))
                 for col in range(650)]
    assert recovered == fixed
    fixed_momentum = [sum(fixed[col] * momentum[col][row] for col in range(650))
                      for row in range(392)]
    expected = [Fraction(0)] * 392
    for row, pair in joint['defect_nonzero_rows']:
        expected[row] = q(pair)
    assert fixed_momentum == expected

    span = []
    for col, vector in enumerate(correction):
        column_insert(span, vector, {col: Fraction(1)})
    assert len(span) == joint['rank'] == 185
    augmented_rank = len(span)
    scalar_relation = None
    relation_count = 0
    for t, vector in enumerate(kernel_momentum):
        new, relation = column_insert(span, vector, {249 + t: Fraction(1)})
        if new:
            augmented_rank += 1
            continue
        relation_count += 1
        response = sum(value * scalar_kernel[col - 249]
                       for col, value in relation.items() if col >= 249)
        if response and scalar_relation is None:
            scalar_relation = {
                'kernel_index': t,
                'scalar_response': [response.numerator, response.denominator],
                'combined_relation': [[col, [value.numerator, value.denominator]]
                                      for col, value in sorted(relation.items())],
            }
    assert len(span) == augmented_rank
    out = {
        'schema': 'theta10_full_j0123_lift_kernel_v1',
        'passed': True,
        'boundary': 'Complete invariant p0 symbol kernel53 against full theta12 correction k0..4 on target j0..3. A nonzero scalar relation is only a necessary first-lift survivor; j4+ and full physical equality remain open. Zero scalar would exclude the j1 coordinate at this first-lift stage, not other scalar grades.',
        'bindings': binding,
        'p0_symbol_rank': 597,
        'p0_kernel_dimension': 53,
        'correction_columns': 249,
        'correction_rank': 185,
        'combined_correction_and_kernel_momentum_rank': augmented_rank,
        'kernel_momentum_relations': relation_count,
        'scalar_j1_rank_on_joint_kernel': int(scalar_relation is not None),
        'scalar_nonzero_relation': scalar_relation,
        'kernel_free_columns': free,
        'scalar_on_kernel': [[value.numerator, value.denominator] for value in scalar_kernel],
        'fixed_42term_kernel_and_momentum_join': True,
    }
    path = BASE / 'theta10_full_j0123_lift_kernel.json'
    path.write_text(json.dumps(out, sort_keys=True, indent=2) + '\n')
    print(path, sha256(path.read_bytes()).hexdigest(),
          augmented_rank, relation_count, int(scalar_relation is not None))


if __name__ == '__main__':
    main()
