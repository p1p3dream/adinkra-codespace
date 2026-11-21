#!/usr/bin/env python3
"""Exact selected first-lift scalar gate for quartic-leading fourform330 sources."""
import hashlib
import json
import sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta5_sextic_affine_rank as affine_rank
import direct_splitting_fourform330_d1_320_theta6_image as sextic
from p06_selector_n1_128_right128_total768_highest import exact_kernel

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
OUT = BASE / 'theta4_first_lift_scalar_gate_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    scalar_path = BASE / 'theta4_symbol_scalar_kernel_v1.json'
    scalar = json.loads(scalar_path.read_text())
    pivot_path = affine_rank.OUT
    pivot = json.loads(pivot_path.read_text())['compact_augmented_witness']
    correction = affine_rank.load_columns(sextic.SELECTED_PAYLOAD)
    residual = affine_rank.load_columns(affine_rank.affine.PAYLOAD, True)[:5]
    columns = correction + residual
    if len(correction) != 105 or len(residual) != 5:
        raise AssertionError('first-lift column ABI')
    rows = defaultdict(dict)
    for row_id, (a, alpha, mask, component) in enumerate(pivot['rows']):
        key = (a, alpha, mask)
        for col_id, col in enumerate(columns):
            value = col.get(key, (0, 0))[component]
            if value:
                rows[row_id][col_id] = value
    rank, kernel = exact_kernel(rows, len(columns))
    if rank != 84 or len(kernel) != 26:
        raise AssertionError(('exact selected rank', rank, len(kernel)))
    scalars = [next((pair[1] for pair in col if pair[0] == 2147483649), 0)
               for col in scalar['scalar_outputs']]
    if scalars != [0, 36960, 177408, -22176, 0]:
        raise AssertionError('scalar coordinate drift')
    scalar_values = [sum(value * coefficient
                         for value, coefficient in zip(scalars, vector[105:]))
                     for vector in kernel]
    if any(scalar_values):
        raise AssertionError(('scalar-positive selected first lift', scalar_values))
    row_basis = {}
    def eliminate(vector, combination):
        while vector:
            lead = min(vector)
            if lead not in row_basis:
                return lead
            factor = vector[lead]
            old, old_combination = row_basis[lead]
            for j, value in old.items():
                new = vector.get(j, 0) - factor * value
                if new:
                    vector[j] = new
                else:
                    vector.pop(j, None)
            for j, value in old_combination.items():
                new = combination.get(j, 0) - factor * value
                if new:
                    combination[j] = new
                else:
                    combination.pop(j, None)
        return None
    for row_id, raw in rows.items():
        vector = {j: Fraction(value) for j, value in raw.items()}
        combination = {row_id: Fraction(1)}
        lead = eliminate(vector, combination)
        if lead is not None:
            factor = vector[lead]
            row_basis[lead] = ({j: value / factor for j, value in vector.items()},
                               {j: value / factor for j, value in combination.items()})
    scalar_row = {105 + j: Fraction(value) for j, value in enumerate(scalars) if value}
    separator = {}
    if eliminate(scalar_row, separator) is not None or scalar_row:
        raise AssertionError('scalar row not in selected target rowspace')
    separator = {row_id: -value for row_id, value in separator.items()}
    if len(separator) != 29:
        raise AssertionError(('separator support', len(separator)))
    for col_id in range(len(columns)):
        response = sum(coefficient * rows[row_id].get(col_id, 0)
                       for row_id, coefficient in separator.items())
        expected = scalars[col_id - 105] if col_id >= 105 else 0
        if response != expected:
            raise AssertionError(('separator column', col_id, response, expected))
    all_rows = defaultdict(dict)
    for col_id, col in enumerate(columns):
        for key, pair in col.items():
            for component, value in enumerate(pair):
                if value:
                    all_rows[(key, component)][col_id] = value
    failures = []
    for vector in kernel:
        failures.append(sum(sum(value * vector[j] for j, value in row.items()) != 0
                            for row in all_rows.values()))
    if any(failures):
        raise AssertionError(('nonpivot selected-row relation failed', failures))
    ranks = {str(p): sextic.rank_with_pivots(columns, p)[0]
             for p in (65521, 65537)}
    if set(ranks.values()) != {84}:
        raise AssertionError(('modular rank', ranks))
    projection_rows = {i: {j: value for j, value in enumerate(vector[105:]) if value}
                       for i, vector in enumerate(kernel)}
    projection_rank, _ = exact_kernel(projection_rows, 5)
    if projection_rank != 3:
        raise AssertionError(('source projection rank', projection_rank))
    report = {'schema': 'direct-splitting-fourform330-theta4-first-lift-scalar-gate-v1',
              'passed': True, 'theta4_source_channels': 30,
              'theta4_symbol_kernel_dimension': 5,
              'theta4_scalar_rank_on_symbol_kernel': 1,
              'theta6_correction_columns': 105,
              'selected_target_rows': len(all_rows),
              'selected_exact_rank': rank,
              'selected_first_lift_kernel_dimension': len(kernel),
              'selected_source_projection_dimension': projection_rank,
              'selected_kernel_basis_correction105_plus_source5': kernel,
              'selected_kernel_relation_failures': failures,
              'scalar_coordinate_on_five_symbol_generators': scalars,
              'scalar_values_on_all_selected_kernel_relations': scalar_values,
              'scalar_separator_support': len(separator),
              'scalar_separator_on_pivot_target_rows':
                  [[row_id, value.numerator, value.denominator]
                   for row_id, value in sorted(separator.items())],
              'two_prime_ranks': ranks,
              'bindings': {str(p.relative_to(ROOT)): sha(p) for p in
                           (scalar_path, pivot_path, sextic.OUT, sextic.SELECTED_PAYLOAD,
                            affine_rank.affine.OUT, affine_rank.affine.PAYLOAD)},
              'boundary': 'Every Spin9-invariant theta4-leading source in the full p0 P320 symbol kernel that admits a regular theta6 first lift has zero L330 theta2 singlet. This selected necessary gate is not a full first lift, other leading degree, C_sigma, Fhat, quotient, or off-shell result.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'rank': rank, 'rows': len(all_rows),
                      'relations': len(kernel), 'scalar': scalars}))


if __name__ == '__main__':
    main()
