#!/usr/bin/env python3
"""Scoped grade12 h9 necessary rank with complete ambient h8 row screens."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / 'docs/11d-offshell-work/P06'
RAW = P06 / 'actual-image-curvature-fourform-grade12-h9-two-row-raw-rank.json'
TARGET_AUDIT = P06 / 'actual-image-curvature-fourform-grade12-h9-fourteen-target-independent-audit.json'
N8 = [P06 / f'actual-image-curvature-fourform-grade12-h9-n8-indexed-row{i}.json' for i in (1, 2)]
N8_CHARACTER = P06 / 'actual-image-curvature-fourform-grade12-h9-n8-weight-independent-audit.json'
W8 = P06 / 'actual-image-selector-n8-radial-wedge-control.json'
LOWER = P06 / 'actual-image-curvature-fourform-grade16-h7-complete-independent-audit.json'
H7 = P06 / 'actual-image-curvature-fourform-grade12-h7-necessary-independent-audit.json'
OUT = P06 / 'actual-image-curvature-fourform-grade12-h9-two-row-necessary-reduction.json'


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    paths = [RAW, TARGET_AUDIT, *N8, N8_CHARACTER, W8, LOWER, H7]
    raw, target_audit, row1, row2, character, wedge, lower, h7 = [
        json.loads(path.read_text()) for path in paths]
    assert all(item['passed'] for item in (raw, target_audit, row1, row2,
                                          character, wedge, lower, h7))
    assert raw['valid_selector_inference'] is False
    assert character['total_raw_columns'] == 532214
    assert wedge['direct_8factorial_checks'] == 32 and wedge['nonzero_controls'] > 0
    selected = ((54817, 26898), (27031, 5739))
    sectors = [91345, 174762, 91345, 174762]
    controls = []
    for receipt, (inp, out) in zip((row1, row2), selected):
        assert receipt['full_raw_target_weight_basis_zero']
        entries = [x for x in receipt['entries'] if 'sector' in x]
        assert [x['target_weight_columns_scanned_until_first_hit'] for x in entries] == sectors
        assert all(x['first_nonzero_raw_weight_basis'] is None for x in entries)
        assert all((x['unit_input'], x['unit_output']) == (inp, out) for x in entries)
        control = next(x['unrestricted_physical_tensor_positive_control']
                       for x in receipt['entries'] if 'unrestricted_physical_tensor_positive_control' in x)
        assert control['exact_row'] != ['0', '0']
        controls.append({'unit_input_output': [inp, out], 'positive_control': control,
                         'one_coefficient_mutation_delta': control['exact_row']})
    assert lower['complete_ambient_N6_raw_weight_row_zero_both']
    branches = {}
    for branch in ('plus', 'minus'):
        source = raw['branches'][branch]
        assert source['post_h7_source_dimension'] == 14
        assert source['raw_h9_target_rank'] == 2
        assert source['determinant'] == -1427426476148215775232000
        branches[branch] = {'post_h7_source_dimension': 14,
                            'h9_selected_row_rank': 2,
                            'remaining_necessary_source_dimension': 12,
                            'raw_target_minor_basis_indices': [0, 1],
                            'raw_target_minor_determinant': source['determinant']}
    report = {'schema': 'p06-grade12-h9-two-row-necessary-reduction-v1',
              'passed': True, 'independent_N8_full_row_replay_pending': True,
              'valid_full_grade12_selector_inference': False,
              'selected_rows': [list(pair) for pair in selected],
              'N8_raw_type768_weight_columns_zero_per_row': 532214,
              'ambient_h8_correction': 'N8+sN6+s²N4+s³N2+s⁴N0; N8 full raw-weight screens are new, lower terms are s times the independently sealed grade16 h7 h6 correction on identical literal rows',
              'unrestricted_controls_and_mutations': controls,
              'branches': branches,
              'input_sha256': {str(path.relative_to(ROOT)): sha(path) for path in paths},
              'scope': 'Provisional bounded necessary reduction 14→12 for homogeneous grade12 strict regular-G4 on common A\'. Independent full N8 row replay required before promotion; higher heights, mixed grades and off-shell existence remain open.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT), branches)


if __name__ == '__main__':
    main()
