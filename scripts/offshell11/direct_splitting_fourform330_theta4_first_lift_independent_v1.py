#!/usr/bin/env python3
"""Independent selected-matrix and direct L330 coordinate replay for theta4."""
import gzip
import hashlib
import itertools
import json
import sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta4_image as q4
import direct_splitting_fourform330_d1_320_theta4_lowering as lowering
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
OUT = BASE / 'theta4_first_lift_independent_v1.json'
TARGET = 2147483649


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def columns(path):
    with gzip.open(path, 'rt') as handle:
        payload = json.load(handle)['columns']
    return [{(a, alpha, mask, part): value
             for a, alpha, mask, re, im in records
             for part, value in ((0, re), (1, im)) if value}
            for records in payload]


def selected(a, alpha, mask):
    word = (mask * 0x9e3779b97f4a7c15 + (a * 32 + alpha + 1) *
            0xbf58476d1ce4e5b9) & ((1 << 64) - 1)
    word ^= word >> 30
    word = word * 0xbf58476d1ce4e5b9 & ((1 << 64) - 1)
    word ^= word >> 27
    word = word * 0x94d049bb133111eb & ((1 << 64) - 1)
    word ^= word >> 31
    return word % 32 == 0


def modular_row_rank(rows, prime):
    basis = {}
    for raw in rows:
        row = {j: value % prime for j, value in raw.items() if value % prime}
        while row:
            lead = min(row)
            old = basis.get(lead)
            if old is None:
                scale = pow(row[lead], -1, prime)
                basis[lead] = {j: value * scale % prime for j, value in row.items()}
                break
            factor = row.pop(lead)
            for j, value in old.items():
                if j == lead:
                    continue
                new = (row.get(j, 0) - factor * value) % prime
                if new:
                    row[j] = new
                else:
                    row.pop(j, None)
    return len(basis)


def main():
    gate_path = BASE / 'theta4_first_lift_scalar_gate_v1.json'
    gate = json.loads(gate_path.read_text())
    basis = gate['selected_kernel_basis_correction105_plus_source5']
    if len(basis) != 26 or any(len(row) != 110 for row in basis):
        raise AssertionError('saved exact kernel ABI')
    correction_path = BASE / 'theta6_selected_columns.json.gz'
    defect_path = BASE / 'theta5_affine_sparse.json.gz'
    all_columns = columns(correction_path) + [
        {key: value for key, value in col.items() if selected(*key[:3])}
        for col in columns(defect_path)[:5]]
    if len(all_columns) != 110:
        raise AssertionError('selected columns')
    rows = defaultdict(dict)
    for j, column in enumerate(all_columns):
        for key, value in column.items():
            rows[key][j] = value
    failures = [sum(sum(value * vector[j] for j, value in row.items()) != 0
                    for row in rows.values()) for vector in basis]
    if any(failures):
        raise AssertionError('saved kernel fails full selected rows')
    pivot_path = BASE / 'theta5_sextic_affine_rank.json'
    pivot = json.loads(pivot_path.read_text())['compact_augmented_witness']['rows']
    pivot_rows = [rows[(a, alpha, mask, part)]
                  for a, alpha, mask, part in pivot]
    ranks = {str(p): modular_row_rank(pivot_rows, p) for p in (65521, 65537)}
    if ranks != {'65521': 84, '65537': 84}:
        raise AssertionError(('pivot lower bounds', ranks))
    scalar_symbol_path = BASE / 'theta4_symbol_scalar_kernel_v1.json'
    symbol = json.loads(scalar_symbol_path.read_text())
    vectors = [v[:30] for v in json.loads((BASE / 'theta4_image.json').read_text())
               ['exact_kernel_basis'] if v[30:] == [0, 0]]
    phase = json.loads((ROOT / 'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json').read_text())['abstract_spinor_phase_from_physical']
    g, c, h = scalar.frame()
    spinor = q4.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1] + g[6], g[1] - g[6]] + h
    with gzip.open(lowering.PAYLOAD, 'rt') as handle:
        modules = json.load(handle)['modules']
    source_receipt = json.loads(lowering.OUT.read_text())
    direct_channel_values = []
    for branch in q4.LABELS:
        kind = branch[:2] if branch.startswith('84') else branch
        exts = list(itertools.combinations(range(9), lowering.LENGTHS[kind]))
        transformed = {ext: q4.vector_transport(ext, branch) for ext in exts}
        for j, _ in enumerate(source_receipt['modules'][kind]['copy_labels']):
            source = q4.source_column([row[j] for row in modules[kind]],
                                      exts, transformed, spinor)
            value = 0j
            for form in itertools.combinations(range(11), 4):
                four = c.copy()
                for a in form:
                    four = four @ gamma[a]
                for r in range(32):
                    if TARGET >> r & 1:
                        continue
                    for s in range(r + 1, 32):
                        if TARGET >> s & 1:
                            continue
                        mask = TARGET | (1 << r) | (1 << s)
                        coefficient = source.get((form, mask), 0)
                        if coefficient:
                            bits = [i for i in range(32) if mask >> i & 1]
                            i, k = bits.index(r), bits.index(s)
                            value += coefficient * four[r, s] * (-1 if (i + k - 1) & 1 else 1)
            direct_channel_values.append(q4.gaussian(value))
    direct_scalar = [sum(vector[j] * direct_channel_values[j][0] for j in range(30))
                     for vector in vectors]
    if direct_scalar != [0, 36960, 177408, -22176, 0]:
        raise AssertionError(('direct scalar replay', direct_scalar))
    if any(pair[1] for pair in direct_channel_values):
        raise AssertionError('unexpected imaginary scalar channel')
    pulled = [sum(vector[105 + j] * direct_scalar[j] for j in range(5))
              for vector in basis]
    if any(pulled):
        raise AssertionError('scalar survives selected lift')
    separator = [(row_id, Fraction(numerator, denominator))
                 for row_id, numerator, denominator in
                 gate['scalar_separator_on_pivot_target_rows']]
    if len(separator) != 29:
        raise AssertionError('separator support')
    separator_errors = []
    for col_id in range(110):
        response = sum(value * pivot_rows[row_id].get(col_id, 0)
                       for row_id, value in separator)
        expected = direct_scalar[col_id - 105] if col_id >= 105 else 0
        if response != expected:
            separator_errors.append(col_id)
    if separator_errors:
        raise AssertionError(('separator mismatch', separator_errors))
    mutant = list(basis[0]); mutant[0] += 1
    mutation = sum(sum(value * mutant[j] for j, value in row.items()) != 0
                   for row in rows.values())
    if not mutation:
        raise AssertionError('mutation not detected')
    report = {'schema': 'direct-splitting-fourform330-theta4-first-lift-independent-v1',
              'passed': True, 'selected_rows': len(rows),
              'full_row_relation_failures': failures,
              'pivot_modular_lower_bounds': ranks,
              'direct_scalar_on_five_symbol_generators': direct_scalar,
              'scalar_on_26_lift_relations': pulled,
              'scalar_separator_support': len(separator),
              'scalar_separator_column_errors': separator_errors,
              'source_channel_scalar_values': direct_channel_values,
              'mutation_detected_rows': mutation,
              'bindings': {str(p.relative_to(ROOT)): sha(p)
                           for p in (gate_path, correction_path, defect_path,
                                     pivot_path, scalar_symbol_path, lowering.OUT,
                                     lowering.PAYLOAD)},
              'boundary': 'Independent full selected-row replay and independently ordered direct gamma-four scalar coordinate on all 30 source channels. Source transport uses the pinned corrected primal ABI; full first lift and other categories remain open.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'rows': len(rows), 'direct_scalar': direct_scalar,
                      'mutation': mutation}))


if __name__ == '__main__':
    main()
