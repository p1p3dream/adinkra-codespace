#!/usr/bin/env python3
"""Independent exact binder for the scoped homogeneous grade-twelve selector gate."""
from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / 'docs/11d-offshell-work/P06'
PRODUCER = P06 / 'actual-image-curvature-fourform-grade12-h9-post-h7-full-output-final-gate.json'
OUT = P06 / 'actual-image-curvature-fourform-grade12-h9-post-h7-full-output-final-independent-audit.json'
COUNT = {2: (836, 1733, 836, 1733),
         4: (13286, 25932, 13286, 25932),
         6: (57415, 110271, 57415, 110271),
         8: (91345, 174762, 91345, 174762)}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rank_two(rows):
    assert len(rows) == 2 and all(len(row) == 3 for row in rows)
    return any(rows[0][i]*rows[1][j] - rows[0][j]*rows[1][i]
               for i in range(3) for j in range(i + 1, 3))


def main():
    producer = json.loads(PRODUCER.read_text())
    assert producer['passed']
    bound = {}
    data = {}
    for relative, expected in producer['input_sha256'].items():
        path = ROOT / relative
        assert path.exists() and sha(path) == expected, relative
        bound[relative] = expected
        if path.suffix == '.json':
            value = json.loads(path.read_text())
            assert value['passed'], relative
            data[path.name] = value
    full = data['actual-image-curvature-fourform-grade12-full29-stream-rank.json']
    full_ind = data['actual-image-curvature-fourform-grade12-full29-stream-independent-audit.json']
    assert len(full['ordered_columns']) == full_ind['columns'] == 29
    for branch in ('plus', 'minus'):
        assert full['branches'][branch]['C_rank'] == 3
        assert full_ind['branches'][branch]['kernel_dimension'] == 26
    h1 = data['actual-image-curvature-fourform-grade12-q5-h1-independent-audit.json']
    assert int(h1['target_minor']) != 0
    assert all(int(h1['C_kernel_q5_projection'][branch]['minor']) != 0
               for branch in ('plus', 'minus'))
    assert h1['N0_two_sector_split_ket_supports'] == [[0, 0]] * 3
    # Rebuild every prior dimension step from its independently audited gate.
    h3 = data['actual-image-curvature-fourform-grade12-h3-necessary-independent-audit.json']
    h5 = data['actual-image-curvature-fourform-grade12-h5-necessary-independent-audit.json']
    h7 = data['actual-image-curvature-fourform-grade12-h7-necessary-independent-audit.json']
    h9 = data['actual-image-curvature-fourform-grade12-h9-necessary-independent-audit.json']
    h11 = data['actual-image-curvature-fourform-grade12-h11-fourth-row-independent-audit.json']
    h13 = data['actual-image-curvature-fourform-grade12-h13-third-row-independent-audit.json']
    h5b = data['actual-image-curvature-fourform-grade12-h5-post-h13-necessary-reduction-independent-audit.json']
    h9b = data['actual-image-curvature-fourform-grade12-h9-post-h5-necessary-reduction-independent-audit.json']
    h7b = data['actual-image-curvature-fourform-grade12-h7-post-h9-two-row-full-output-necessary-independent-audit.json']
    chain = [26, 26 - 3]
    for stage, before, rank, after in (
        (h3, 'h1_residual_dimension', 'h3_row_rank', 'necessary_dimension_after_h3'),
        (h5, 'h3_residual_dimension', 'h5_rank', 'necessary_dimension_after_h5'),
        (h7, 'post_h5_dimension', 'h7_row_rank', 'necessary_dimension_after_h7'),
        (h9, 'post_h7_dimension', 'h9_row_rank', 'necessary_dimension_after_h9')):
        for branch in ('plus', 'minus'):
            row = stage['branches'][branch]
            assert row[before] == chain[-1] and row[after] == row[before] - row[rank]
        chain.append(stage['branches']['plus'][after])
    assert h11['post_h9_dimension'] == chain[-1]
    assert h11['independent_exact_rank_both_branches'] == 4
    chain.append(h11['necessary_remaining_dimension'])
    assert h13['post_h11_dimension'] == chain[-1]
    assert h13['independent_three_row_rank_both_branches'] == 3
    chain.append(h13['necessary_remaining_dimension'])
    for gate in (h5b, h9b):
        step = gate['necessary_source_dimension']
        assert step['before'] == chain[-1] and step['after'] == step['before'] - 1
        chain.append(step['after'])
    assert h7b['post_h9_source_dimension'] == chain[-1]
    assert h7b['necessary_remaining_dimension'] == chain[-1] - 2
    chain.append(h7b['necessary_remaining_dimension'])
    assert chain == [26, 23, 19, 16, 14, 12, 8, 5, 4, 3, 1]
    h7p = data['actual-image-curvature-fourform-grade12-h7-post-h9-two-row-full-output-necessary.json']
    raw = data['actual-image-curvature-fourform-grade12-h9-conditional-h7-line-full-output-independent-audit.json']
    rawp = data['actual-image-curvature-fourform-grade12-h9-conditional-h7-line-full-output-canary.json']
    n0 = data['actual-image-curvature-fourform-grade12-h9-post-h7-n0-row0-independent-audit.json']
    assert all(sector['selected_Fhat_row'] == [0, 0] for sector in n0['rows'][0]['sectors'])
    for degree in (2, 4, 6, 8):
        name = f'actual-image-curvature-fourform-grade12-h9-post-h7-n{degree}-row0-independent-audit.json'
        entries = data[name]['entries']
        assert tuple(row['raw_target_weight_columns'] for row in entries) == COUNT[degree]
        assert all(row['all_rows_zero'] and row['unit_input_output'] == [0, 2]
                   for row in entries)
        control = data[f'actual-image-curvature-fourform-grade12-h9-post-h7-n{degree}-row0-control-independent-audit.json']
        assert control['passed']
    branches = {}
    for branch in ('plus', 'minus'):
        old = h7p['branches'][branch]
        rows = [[int(value) for value in row] for row in old['two_full_Fhat_T_right_Q_rows']]
        line = old['primitive_survivor_in_post_h9_coordinates']
        assert rank_two(rows)
        assert all(sum(x*y for x, y in zip(row, line)) == 0 for row in rows)
        assert math.gcd(*line) == 1
        assert h7b['branches'][branch]['primitive_survivor'] == line
        assert all(value == 0 for value in h7b['branches'][branch]['all_six_h7_source_coordinates_zero'].values())
        value = int(raw['branches'][branch]['raw_full_fhat_cell_common_1024_scale'])
        assert value and value == int(rawp['branches'][branch]['raw_target_cell_common_1024_scale'])
        assert raw['branches'][branch]['conditional_line'] == line
        assert value == int(producer['branches'][branch]['h9_raw_target_common_1024_scale'])
        branches[branch] = {'primitive_h7_line': line, 'h7_selected_rank': 2,
                            'h9_raw_cell': str(value), 'ambient_h8_row_zero': True,
                            'necessary_final_dimension': 0}
    chain.append(0)
    assert chain == producer['necessary_source_dimension_chain']
    assert producer['complete_strict_regular_source_columns'] == 29
    assert producer['generic_nonnull_C_kernel_dimension_both_branches'] == 26
    report = {'schema': 'p06-grade12-h9-post-h7-full-output-final-independent-audit-v1',
              'passed': True, 'source_columns': 29,
              'necessary_dimension_chain': chain,
              'ambient_h8_raw_weight_columns': {str(k): sum(v) for k,v in COUNT.items()},
              'branches': branches,
              'scope': 'Independent binding and exact rank/zero review of the complete homogeneous grade-12 strict regular-G4 common-A-prime selector gate. The selector-compatible source space is zero in both sign branches. No conclusion about mixed grades, poles, changed parents, or off-shell existence.',
              'producer_sha256': sha(PRODUCER), 'input_sha256': bound}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
