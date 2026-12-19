#!/usr/bin/env python3
"""A block-triangular minor forcing old/hook scalar-image overlap."""

import hashlib
import json
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[2]
OLD = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
BASE = ROOT / 'results/direct_splitting_hook_parent_320_20261116'
INVENTORY = BASE / 'scalar_inventory_v1.json'
INDEX = OLD / 'coupled_vector_320_full_scalar_band_index_v1.json'
OLD_MATRIX = OLD / 'coupled_vector_320_normalized_scalar_full_v1.json'
K0 = BASE / 'hook429_k0_physical_operator_v1.json'
BLOCKS = [BASE / f'hook429_k{k}_active_factor_v1.json' for k in range(1, 7)]
OUT = BASE / 'hook429_active_rank_forced_overlap_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def minor_certificate(matrix, prime):
    work = matrix.copy()
    row_ids = list(range(matrix.shape[0]))
    selected_cols = []
    rank = 0
    for col in range(matrix.shape[1]):
        candidates = np.flatnonzero(work[rank:, col])
        if not len(candidates):
            continue
        pivot = rank + int(candidates[0])
        if pivot != rank:
            work[[rank, pivot]] = work[[pivot, rank]]
            row_ids[rank], row_ids[pivot] = row_ids[pivot], row_ids[rank]
        inverse = pow(int(work[rank, col]), -1, prime)
        work[rank, col:] = work[rank, col:] * inverse % prime
        below = np.flatnonzero(work[rank + 1:, col]) + rank + 1
        if len(below):
            factor = work[below, col].copy()
            work[below, col:] = (
                work[below, col:] - factor[:, None] * work[rank, col:]
            ) % prime
        selected_cols.append(col)
        rank += 1
    selected_rows = row_ids[:rank]
    square = matrix[np.ix_(selected_rows, selected_cols)].copy()
    determinant = 1
    for col in range(rank):
        candidates = np.flatnonzero(square[col:, col])
        assert len(candidates)
        pivot = col + int(candidates[0])
        if pivot != col:
            square[[col, pivot]] = square[[pivot, col]]
            determinant = -determinant % prime
        value = int(square[col, col])
        determinant = determinant * value % prime
        inverse = pow(value, -1, prime)
        below = np.flatnonzero(square[col + 1:, col]) + col + 1
        if len(below):
            factor = square[below, col] * inverse % prime
            square[below, col:] = (
                square[below, col:] - factor[:, None] * square[col, col:]
            ) % prime
    assert determinant
    return {'rank': rank, 'source_columns': selected_cols,
            'target_rows': selected_rows, 'determinant_mod_prime': determinant}


def main():
    inventory = json.loads(INVENTORY.read_text())
    index = json.loads(INDEX.read_text())
    old = json.loads(OLD_MATRIX.read_text())
    k0 = json.loads(K0.read_text())
    reports = [json.loads(path.read_text()) for path in BLOCKS]
    assert all(x['passed'] for x in [inventory, index, old, k0, *reports])
    assert old['shape'] == [496, 393]
    assert k0['attempts'][0]['coefficient_matrix'] == [
        [[0, 185856], [0, 0]], [[0, 0], [0, 0]]]
    old_low_columns = sum(x['source_columns'] for x in index[
        'by_radical_degree'][:7])
    low_target_rows = sum(x['target_rows'] for x in index[
        'by_radical_degree'][:8])
    assert (old_low_columns, low_target_rows) == (132, 220)
    assert all(row < low_target_rows for row, col, *_ in old['entries']
               if col < old_low_columns)
    target_rows = {(x['radical_degree'], tuple(x['radical_weight_doubled']),
                    x['factor_highest_copy']): x['row']
                   for x in index['target_line_ids']}
    source_offsets = []
    offset = 0
    for degree, record in enumerate(inventory['hook_parent_results']['429'][
            'by_radical_degree']):
        source_offsets.append(offset)
        offset += record['new_scalar_source_lines']
    assert offset == 514
    rank_by_degree = []
    checks = []
    old_low_checks = []
    for prime in (65537, 998244353):
        phase = pow(3, (prime - 1) // 4, prime)
        assert phase * phase % prime == prime - 1
        for s_value in (0, 1):
            old_low = np.zeros((low_target_rows, old_low_columns), dtype=np.int64)
            for row, col, power, rn, rd, inn, ind in old['entries']:
                if col >= old_low_columns:
                    continue
                value = (rn * pow(rd, -1, prime) +
                         phase * inn * pow(ind, -1, prime)) % prime
                old_low[row, col] = (old_low[row, col] +
                                     value * pow(s_value, power, prime)) % prime
            old_minor = minor_certificate(old_low, prime)
            assert old_minor['rank'] == old_low_columns
            old_low_checks.append({'prime': prime, 's_value': s_value,
                                   'rank': old_minor['rank'],
                                   'selected_target_rows': old_minor['target_rows'],
                                   'determinant_mod_prime':
                                   old_minor['determinant_mod_prime']})
        blocks = []
        global_source_columns = []
        global_target_rows = []
        determinant = 1
        for degree in range(7):
            allowed = inventory['hook_parent_results']['429'][
                'by_radical_degree'][degree]['matched_irreps']
            actual = ([{'weight_doubled': [0, 0, 0, 0],
                        'source_columns': 2, 'target_rows': 2,
                        'coefficient_denominator': 1,
                        'coefficient_numerators': k0['attempts'][0][
                            'coefficient_matrix'], 'exact_coefficient_rank': 1}]
                      if degree == 0 else [reports[0]] if degree == 1
                      else reports[degree - 1]['blocks'])
            assert [x['weight_doubled'] for x in actual] == [x[:4] for x in allowed]
            local_source_offset = 0
            degree_rank = 0
            for block in actual:
                weight = tuple(block['weight_doubled'])
                assert block['source_columns'] == next(
                    x[4] for x in allowed if tuple(x[:4]) == weight)
                denominator = block['coefficient_denominator']
                values = block['coefficient_numerators']
                matrix = np.array([[(real + phase * imag) *
                                    pow(denominator, -1, prime) % prime
                                    for real, imag in row] for row in values],
                                  dtype=np.int64)
                assert matrix.shape == (block['target_rows'], block['source_columns'])
                minor = minor_certificate(matrix, prime)
                assert minor['rank'] == block['exact_coefficient_rank']
                source_columns = [source_offsets[degree] + local_source_offset + j
                                  for j in minor['source_columns']]
                rows = [target_rows[(degree, weight, j)]
                        for j in minor['target_rows']]
                global_source_columns.extend(source_columns)
                global_target_rows.extend(rows)
                determinant = determinant * minor['determinant_mod_prime'] % prime
                degree_rank += minor['rank']
                blocks.append({'degree': degree, 'weight_doubled': list(weight),
                               'rank': minor['rank'],
                               'source_columns': source_columns,
                               'target_rows': rows,
                               'diagonal_minor_determinant_mod_prime':
                               minor['determinant_mod_prime']})
                local_source_offset += block['source_columns']
            assert local_source_offset == sum(x[4] for x in allowed)
            if prime == 65537:
                rank_by_degree.append(degree_rank)
            else:
                assert rank_by_degree[degree] == degree_rank
        assert rank_by_degree == [1, 7, 12, 19, 23, 30, 34]
        assert len(global_source_columns) == len(global_target_rows) == 126
        assert len(set(global_source_columns)) == len(set(global_target_rows)) == 126
        assert determinant
        checks.append({'prime': prime, 'phase': phase,
                       'block_diagonal_minor_order': 126,
                       'minor_determinant_constant_term_mod_prime': determinant,
                       'selected_hook_source_columns': global_source_columns,
                       'selected_target_rows': global_target_rows,
                       'blocks': blocks})
    report = {
        'schema': 'hook429_active_rank_forced_overlap_v1', 'passed': True,
        'hook_rank_lower_bound_generic_and_s0': 126,
        'rank_by_radical_degree_0_through_6': rank_by_degree,
        'old_generic_rank': 393, 'old_s0_rank': 387,
        'target_dimension': 496,
        'generic_old_hook_overlap_lower_bound': 23,
        's0_old_hook_overlap_lower_bound': 17,
        'low_degree_old_source_columns': old_low_columns,
        'low_degree_hook_source_columns': 171,
        'low_degree_target_rows': low_target_rows,
        'low_degree_old_rank_generic_and_s0': 132,
        'low_degree_generic_old_hook_overlap_lower_bound': 38,
        'low_degree_s0_old_hook_overlap_lower_bound': 38,
        'low_degree_old_minor_checks': old_low_checks,
        'checks': checks,
        'proof': 'At s=0, the radical action preserves degree in its active part and raises degree by one in its wedge part. In increasing degree order the selected 126-square minor is block lower triangular, so its determinant is the product of the displayed nonzero diagonal minors. The s-linear contraction changes only higher polynomial coefficients, leaving this nonzero constant term. Hence the hook scalar operator has generic and special-fibre rank at least 126. Sources of radical degree at most six map only to target degrees at most seven, a 220-dimensional subspace. The old 132-column restriction has full rank at both the generic point and s=0. Dimension inclusion-exclusion inside this smaller target gives overlap at least 132+126-220=38. The weaker full-target bound is 393+126-496=23.',
        'boundary': 'Nonzero old/hook scalar-image overlap and rational mixed-source relations for this specified enlarged parent. No explicit relation, null-regular leading section, gauge descent, intrinsic physical readout, odd16 closure, off-shell multiplet, or unrestricted irreducibility claim.',
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                         (INVENTORY, INDEX, OLD_MATRIX, K0, *BLOCKS,
                          Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'output': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'rank_by_degree': rank_by_degree,
                      'rank_lower_bound': 126,
                      'generic_low_degree_overlap_lower_bound': 38,
                      'determinants': [x['minor_determinant_constant_term_mod_prime']
                                       for x in checks]}))


if __name__ == '__main__':
    main()
