#!/usr/bin/env python3
"""Whole theta10 j1 scalar against p0 and one full j0..3 lift obstruction."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

ROOT = Path('results/direct_splitting_fourform330_d1_20261031')


def load(name):
    p = ROOT / name
    return json.loads(p.read_text()), sha256(p.read_bytes()).hexdigest()


def q(pair):
    return Fraction(*pair)


def insert(basis, row):
    work = {i: v for i, v in enumerate(row) if v}
    for pivot in sorted(basis):
        scale = work.get(pivot, 0)
        if not scale:
            continue
        for col, value in basis[pivot].items():
            new = work.get(col, 0) - scale * value
            if new:
                work[col] = new
            else:
                work.pop(col, None)
    if not work:
        return False
    pivot = min(work)
    scale = work[pivot]
    basis[pivot] = {col: value / scale for col, value in work.items()}
    return True


def main():
    prior, prior_sha = load('theta10_scalar_j01_rowspace.json')
    joint, joint_sha = load('theta12_j0123_42term_joint_36_84p_84n_126.json')
    assert prior['passed'] and joint['passed']
    labels = [tuple(x) for x in prior['source_labels']]
    index = {label: i for i, label in enumerate(labels)}
    assert len(labels) == 650
    bindings = {
        str(ROOT / 'theta10_scalar_j01_rowspace.json'): prior_sha,
        str(ROOT / 'theta12_j0123_42term_joint_36_84p_84n_126.json'): joint_sha,
    }
    # Reconstruct the complete 1,320 real p0 symbol rows from archived sectors.
    basis = {}
    row_count = 0
    for j in range(10):
        for target in ['16', '128']:
            path = (ROOT / (f'theta9_target_pair_j{j}_{target}_low.json'
                            if j < 3 or j > 5
                            else f'theta9_pair_j{j}_{target}_sector_v2.json'))
            if not path.exists() and (j, target) == (3, '128'):
                path = ROOT / 'theta9_pair_j3_128.json'
            dim = json.loads(path.read_text())['paired_invariant_target_dimension']
            bindings[str(path)] = sha256(path.read_bytes()).hexdigest()
            rows = [[Fraction(0) for _ in labels] for _ in range(2 * dim)]
            for k in (j, j + 1):
                if k > 10:
                    continue
                branches = sorted({(ext, branch) for degree, ext, branch, copy in labels
                                   if degree == k})
                for ext, branch in branches:
                    name = f'theta10_adjoint_k{k}_{branch}_j{j}_{target}.json'
                    data, digest = load(name)
                    bindings[str(ROOT / name)] = digest
                    for local, copy in enumerate(data['copies']):
                        col = index[(k, ext, branch, copy)]
                        for t, pair in enumerate(data['projected_d0_values_rational_pairs'][local]):
                            rows[2 * t][col] = q(pair[0])
                            rows[2 * t + 1][col] = q(pair[1])
            for row in rows:
                insert(basis, row)
                row_count += 1
    assert row_count == 1320 and len(basis) == 597
    for row in prior['obstruction_rows']:
        insert(basis, [q(x) for x in row])
    rank_old = len(basis)
    assert rank_old == 598

    # Pair the new theta12 cokernel separator with momentum on every source.
    new = [Fraction(0) for _ in labels]
    old_rows = [tuple(x) for x in load('theta12_necessary_j012_rank.json')[0]['target_row_labels']]
    for row_index, value in joint['separator']['rows']:
        if row_index < 160:
            j, target, t, component = old_rows[row_index]
            component = 0 if component == 're' else 1
        elif row_index < 256:
            j, target, t, component = 3, '16', (row_index - 160) // 2, (row_index - 160) % 2
        else:
            j, target, t, component = 3, '128', (row_index - 256) // 2, (row_index - 256) % 2
        weight = q(value)
        branches = sorted({(ext, branch) for degree, ext, branch, copy in labels
                           if degree == j})
        for ext, branch in branches:
            name = f'theta10_momentum_pullback_k{j}_{branch}_j{j}_{target}.json'
            path = ROOT / name
            if not path.exists():
                continue
            data, digest = load(name)
            bindings[str(path)] = digest
            for local, copy in enumerate(data['copies']):
                col = index[(j, ext, branch, copy)]
                new[col] += weight * q(data['projected_momentum_values_rational_pairs'][local][t][component])
    witness = prior['scalar_j1_normalized_kernel_witness']['support']
    response = sum(new[i] * Fraction(num, den) for i, num, den in witness)
    assert response == q(joint['separator']['defect_response'])
    insert(basis, new)
    rank_new = len(basis)
    scalar1 = [Fraction(0) for _ in labels]
    for i, text in prior['scalar_j1_nonzero_columns']:
        scalar1[i] = Fraction(text)
    insert(basis, scalar1)
    rank_scalar = len(basis)
    out = {
        'schema': 'theta10_j1_j3_obstruction_rowspace_v1',
        'passed': True,
        'boundary': 'Complete p0 invariant symbol plus three earlier j0..2 obstruction pullbacks and one exact full j0..3 theta12 cokernel pullback. Only the j1 scalar coordinate is tested; more cokernel rows and other scalar coordinates remain open. A rank increment would be a necessary survivor, not a lift.',
        'bindings': bindings,
        'source_columns': 650,
        'p0_target_real_rows': row_count,
        'p0_rank': 597,
        'plus_old_three_rank': rank_old,
        'plus_new_j3_obstruction_rank': rank_new,
        'plus_scalar_j1_rank': rank_scalar,
        'new_obstruction_response_on_42term': [response.numerator, response.denominator],
        'new_obstruction_nonzero_columns': [
            [i, [v.numerator, v.denominator]] for i, v in enumerate(new) if v
        ],
    }
    path = ROOT / 'theta10_j1_j3_obstruction_rowspace.json'
    path.write_text(json.dumps(out, sort_keys=True, indent=2) + '\n')
    print(path, sha256(path.read_bytes()).hexdigest(),
          rank_old, rank_new, rank_scalar)


if __name__ == '__main__':
    main()
