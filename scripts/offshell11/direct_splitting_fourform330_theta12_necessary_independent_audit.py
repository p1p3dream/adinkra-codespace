#!/usr/bin/env python3
"""Independent exact theta12 j0..2 necessary image and separator audit."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import Counter
from fractions import Fraction
from pathlib import Path

import p06_grade24_h3_type768_highest_gate as spin
from direct_splitting_fourform330_theta10_full_character_independent_audit import (
    SOURCES, TARGETS, convolution, multiplicity)

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
PRIMARY = BASE / 'theta12_necessary_j012_rank.json'
PRE = BASE / 'theta12_lift_preflight.json'
OUT = BASE / 'theta12_necessary_j012_independent_audit.json'
BRANCHES = (('36', '36'), ('84', '84p'), ('84', '84n'), ('126', '126'))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def fraction(pair):
    return Fraction(pair[0], pair[1])


def column_rank(columns):
    pivots = {}
    for column in columns:
        remaining = {i: value for i, value in enumerate(column) if value}
        while remaining:
            lead = min(remaining)
            old = pivots.get(lead)
            if old is None:
                scale = remaining[lead]
                pivots[lead] = {i: value/scale for i, value in remaining.items()}
                break
            scale = remaining[lead]
            for i, value in old.items():
                new = remaining.get(i, 0) - scale*value
                if new:
                    remaining[i] = new
                else:
                    remaining.pop(i, None)
    return len(pivots)


def character_check(pre):
    spin_weights = [tuple(spin.sw(i)) for i in range(16)]
    exterior = [Counter(tuple(sum(spin_weights[i][axis] for i in word)
                              for axis in range(4))
                        for word in itertools.combinations(range(16), k))
                for k in range(13)]
    source_total = target_total = 0
    for k in range(4):
        weights = convolution(exterior[k], exterior[12-k])
        row = {label: multiplicity(weights, highest) for label, highest in SOURCES.items()}
        row['physical_total'] = row['36'] + 2*row['84'] + row['126']
        assert row == pre['theta12_source_by_radical_degree'][k]
        source_total += row['physical_total']
    for j in range(3):
        weights = convolution(exterior[j], exterior[11-j])
        row = {label: multiplicity(weights, highest) for label, highest in TARGETS.items()}
        row['W320_singlets'] = 4*row['16'] + 2*row['128']
        assert row == pre['theta11_target_by_radical_degree'][j]
        target_total += row['W320_singlets']
    assert (source_total, target_total) == (120, 80)
    return source_total, target_total


def main():
    primary = json.loads(PRIMARY.read_text())
    pre = json.loads(PRE.read_text())
    assert primary['passed'] and pre['passed']
    source_total, target_total = character_check(pre)
    hashes = {str(path.relative_to(ROOT)): sha(path) for path in (PRIMARY, PRE)}
    # Form target coordinate blocks independently from nondegenerate pair receipts.
    block = {}
    labels = []
    defect = []
    for j in range(3):
        for typ in ('16', '128'):
            n = pre['theta11_target_by_radical_degree'][j][typ]
            if n == 0:
                continue
            path = BASE / f'theta11_pair_j{j}_{typ}.json'
            highest_path = BASE / f'theta11_target_highest_fast_j{j}_{typ}.json'
            if not highest_path.exists():
                highest_path = BASE / f'theta11_target_highest_j{j}_{typ}.json'
            pair = json.loads(path.read_text())
            highest = json.loads(highest_path.read_text())
            assert pair['passed'] and highest['passed']
            assert highest['multiplicity'] == n
            assert highest['weight_columns'] - highest['rank'] == n
            assert pair['paired_invariant_target_dimension'] == n*(4 if typ == '16' else 2)
            start = len(defect)
            for i, (real, imag) in enumerate(pair['projected_momentum_values']):
                labels.extend(([j, typ, i, 're'], [j, typ, i, 'im']))
                defect.extend((Fraction(real), Fraction(imag)))
            block[j, typ] = (start, len(defect))
            hashes[str(path.relative_to(ROOT))] = sha(path)
            hashes[str(highest_path.relative_to(ROOT))] = sha(highest_path)
    assert len(defect) == 160 and labels == primary['target_row_labels']
    # Assemble columns from original exact adjoint receipts, not saved matrix rows.
    columns = []
    source_labels = []
    for k in range(4):
        for typ, branch in BRANCHES:
            n = pre['theta12_source_by_radical_degree'][k][typ]
            if not n:
                continue
            highest_path = BASE / f'theta12_source_highest_fast_k{k}_{typ}.json'
            if not highest_path.exists():
                highest_path = BASE / f'theta12_source_highest_k{k}_{typ}.json'
            highest = json.loads(highest_path.read_text())
            assert highest['passed'] and highest['multiplicity'] == n
            assert highest['weight_columns'] - highest['rank'] == n
            hashes[str(highest_path.relative_to(ROOT))] = sha(highest_path)
            adjoints = {}
            for j, target_typ in block:
                if k not in (j, j+1):
                    continue
                path = BASE / f'theta12_adjoint_k{k}_{branch}_j{j}_{target_typ}.json'
                data = json.loads(path.read_text())
                assert data['passed'] and data['copies'] == list(range(n))
                adjoints[j,target_typ] = data['projected_d0_values_rational_pairs']
                hashes[str(path.relative_to(ROOT))] = sha(path)
            for copy in range(n):
                values = [Fraction(0)]*160
                for key, arrays in adjoints.items():
                    first, last = block[key]
                    pairs = arrays[copy]
                    assert len(pairs)*2 == last-first
                    for i, (real, imag) in enumerate(pairs):
                        values[first+2*i] = fraction(real)
                        values[first+2*i+1] = fraction(imag)
                columns.append(values)
                source_labels.append([k, typ, branch, copy])
    assert len(columns) == source_total == 120
    assert source_labels == primary['source_labels']
    for row in range(160):
        assert [columns[col][row] for col in range(120)] == [fraction(x) for x in primary['matrix_rows'][row]]
    assert defect == [fraction(x) for x in primary['defect']]
    rank = column_rank(columns)
    augmented = column_rank([*columns, defect])
    assert (rank, augmented) == (77, 78)
    separator = {tuple(label): fraction(value)
                 for label, value in primary['separator']['support']}
    assert len(separator) == 22
    row_index = {tuple(label): i for i, label in enumerate(labels)}
    weights = {row_index[label]: value for label, value in separator.items()}
    assert all(sum(weights[i]*column[i] for i in weights) == 0 for column in columns)
    response = sum(weights[i]*defect[i] for i in weights)
    assert response == fraction(primary['separator']['defect_response'])
    assert response != 0
    first_weight = next(iter(weights.values()))
    assert first_weight != 0  # A +1 matrix-entry mutation breaks the separator.
    report = {'schema': 'direct-splitting-fourform330-theta12-necessary-j012-independent-audit-v1',
              'passed': True, 'physical_source_channels': source_total,
              'invariant_target_complex_coordinates': target_total,
              'target_real_rows': 160, 'exact_image_rank': rank,
              'defect_augmented_rank': augmented,
              'separator_support': len(weights),
              'separator_defect_value': [response.numerator, response.denominator],
              'all_source_columns_annihilated': True,
              'scope': 'Complete necessary j0..2 invariant quotient for the fixed theta10 19-term source. Exact rank gap excludes a regular first lift of this source once physical adjoint ABI is independently certified. It does not exclude other degree-ten symbols or decide off-shell existence.',
              'input_sha256': hashes}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
