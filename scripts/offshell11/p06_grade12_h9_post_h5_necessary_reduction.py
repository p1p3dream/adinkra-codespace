#!/usr/bin/env python3
"""Bind a complete ambient h8 zero row for the post-h5 h9 target."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

from p06_grade12_h15_source_jet_compression import ROOT, P06, PATHS, residual_basis

H5 = P06 / 'actual-image-curvature-fourform-grade12-h5-post-h13-necessary-reduction-independent-audit.json'
H9 = P06 / 'actual-image-curvature-fourform-grade12-h9-post-h5-global-target-rank.json'
ROW = P06 / 'actual-image-curvature-fourform-grade12-h9-post-h5-row2452-dual-target.json'
CORRECTIONS = {
    8: P06 / 'actual-image-curvature-fourform-grade12-h11-lower-n8-row2452-independent-audit.json',
    6: P06 / 'actual-image-curvature-fourform-grade12-h11-lower-n6-row2452-independent-audit.json',
    4: P06 / 'actual-image-curvature-fourform-grade12-h11-lower-n4-row2452-independent-audit.json',
    2: P06 / 'actual-image-curvature-fourform-grade12-h11-lower-n2-row2452-independent-audit.json',
    0: P06 / 'actual-image-curvature-fourform-grade12-h11-lower-n0-four-rows-independent-audit.json',
}
COUNTS = {8: [91345, 174762, 91345, 174762],
          6: [57415, 110271, 57415, 110271],
          4: [13286, 25932, 13286, 25932],
          2: [836, 1733, 836, 1733]}
OUT = P06 / 'actual-image-curvature-fourform-grade12-h9-post-h5-necessary-reduction.json'


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    h5, h9, target = [json.loads(path.read_text())
                       for path in (H5, H9, ROW)]
    assert all(item['passed'] for item in (h5, h9, target))
    assert len(target['rows']) == 1
    selected = target['rows'][0]
    assert (selected['input'], selected['output']) == (2452, 1641)
    assert selected['fhat_reverse_row'] == [[1641, 660], [2454, -660]]
    corrections = {}
    for radical, path in CORRECTIONS.items():
        audit = json.loads(path.read_text())
        assert audit['passed']
        if radical:
            rows = audit['entries']
            assert [row['raw_target_weight_columns'] for row in rows] == COUNTS[radical]
            assert all(row['all_rows_zero'] and row['unit_input_output'] == [2452, 1641]
                       for row in rows)
            corrections[f'N{radical}'] = {'raw_target_weight_columns': sum(COUNTS[radical]),
                                          'selected_row_zero': True}
        else:
            row = next(row for row in audit['rows']
                       if row['unit_input_output'] == [2452, 1641])
            assert len(row['sectors']) == 2
            assert all(sector['selected_Fhat_row'] == [0, 0] for sector in row['sectors'])
            corrections['N0'] = {'highest_lines': 2, 'selected_row_zero': True}
    data = {name: json.loads(path.read_text()) for name, path in PATHS.items()}
    branches = {}
    for branch in ('plus', 'minus'):
        names, basis = residual_basis(data, branch)
        assert len(basis) == 5
        row = [sum(vector[names.index(name)] * value
                   for name, value in selected['source_values'].items())
               for vector in basis[:4]]
        expected = ([0, 912670123622400, 0, -101407791513600]
                    if branch == 'plus' else
                    [0, 2738010370867200, 0, -2738010370867200])
        assert row == expected
        global_report = h9['branches'][branch]
        assert global_report['h9_global_raw_target_rank'] == 1
        assert global_report['h9_global_raw_target_kernel_dimension'] == 3
        assert global_report['witness_cell'] == [1636, 1641]
        assert [1024 * value for value in row] == [
            -int(value) for value in global_report['witness_row_scaled_by_1024']]
        branches[branch] = {'post_h5_source_dimension': 4,
                            'h9_global_raw_target_rank': 1,
                            'selected_h9_target_row_on_source_basis': [str(value) for value in row],
                            'complete_ambient_h8_correction_row_zero': True,
                            'necessary_selector_source_dimension_after_h9': 3}
    paths = [H5, H9, ROW, *CORRECTIONS.values(), *PATHS.values()]
    report = {
        'schema': 'p06-grade12-h9-post-h5-necessary-reduction-v1',
        'passed': True,
        'branches': branches,
        'selected_literal_row': [2452, 1641],
        'correction_height_eight_inventory': [
            {'radical_degree': n, 's_power': (8-n)//2, **corrections[f'N{n}']}
            for n in (8, 6, 4, 2, 0)],
        'input_sha256': {str(path.relative_to(ROOT)): sha(path)
                         for path in sorted(set(paths))},
        'scope': ('Necessary first-selector reduction from the post-h5 four-plane '
                  'to a three-plane in the strict homogeneous grade12 regular-G4 '
                  'common-parameter family. The h9 row2452 to1641 target is '
                  'nonzero while every ambient h8 '
                  'Morita correction sector vanishes on that exact row. '
                  'Higher target heights and full selector remain open; no '
                  'mixed-grade, pole, changed-parent, or off-shell inference.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
