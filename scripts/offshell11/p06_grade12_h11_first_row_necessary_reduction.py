#!/usr/bin/env python3
"""One-row grade12 h11 necessary selector reduction."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / 'docs/11d-offshell-work/P06'
NAMES = ('h11-seven-row-raw-rank', 'h11-n10-indexed-row2',
         'h9-n8-row2-independent-audit',
         'h7-n6-full-independent-audit',
         'h5-complete-independent-audit',
         'h5-27031-n2-independent-audit',
         'h5-n0-correction-rows')
PATHS = [P06 / f'actual-image-curvature-fourform-grade12-{NAMES[0]}.json',
         P06 / f'actual-image-curvature-fourform-grade12-{NAMES[1]}.json',
         P06 / 'actual-image-curvature-fourform-grade12-h11-n10-row2-independent-audit.json',
         P06 / 'actual-image-curvature-fourform-grade12-h11-twelve-formal-source-manifest.json',
         P06 / 'actual-image-curvature-fourform-grade12-h9-n8-indexed-row2.json',
         P06 / f'actual-image-curvature-fourform-grade12-{NAMES[2]}.json',
         P06 / 'actual-image-curvature-fourform-grade16-h7-n6-indexed-row2.json',
         P06 / f'actual-image-curvature-fourform-grade16-{NAMES[3]}.json',
         P06 / 'actual-image-curvature-fourform-grade16-h5-n4-indexed-row3.json',
         P06 / f'actual-image-curvature-fourform-grade16-{NAMES[4]}.json',
         P06 / f'actual-image-curvature-fourform-grade16-{NAMES[5]}.json',
         P06 / f'actual-image-curvature-fourform-grade16-{NAMES[6]}.json']
OUT = P06 / 'actual-image-curvature-fourform-grade12-h11-first-row-necessary-reduction.json'


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    raw, n10, n10_audit, source, n8_row, n8, n6_row, n6, n4_row, n4, n2, n0 = [
        json.loads(p.read_text()) for p in PATHS]
    assert all(x['passed'] for x in
               (raw, n10, n10_audit, source, n8_row, n8, n6_row, n6,
                n4_row, n4, n2, n0))
    assert len(source['entries']) == 12
    assert all(e['height'] == 11 and e['radical_degree'] + 2 * e['s_order'] == 11
               for e in source['entries'])
    assert raw['selected_rows'][1] == [27031, 5739]
    assert all(raw['branches'][branch]['post_h9_source_dimension'] == 12
               and any(int(x) for x in raw['branches'][branch]['projected_rows'][1])
               for branch in ('plus', 'minus'))
    assert n10['full_raw_target_weight_basis_zero']
    sectors = [57415, 110271, 57415, 110271]
    entries = [e for e in n10['entries'] if 'sector' in e]
    assert [e['target_weight_columns_scanned_until_first_hit'] for e in entries] == sectors
    assert all(e['first_nonzero_raw_weight_basis'] is None for e in entries)
    assert all((e['unit_input'], e['unit_output']) == (27031, 5739) for e in entries)
    positive = next(e['unrestricted_physical_tensor_positive_control']
                    for e in n10['entries'] if 'unrestricted_physical_tensor_positive_control' in e)
    assert positive['exact_row'] != ['0', '0']
    for receipt, sectors in ((n8_row, [91345, 174762, 91345, 174762]),
                             (n6_row, [57415, 110271, 57415, 110271]),
                             (n4_row, [13286, 25932, 13286, 25932])):
        assert receipt['full_raw_target_weight_basis_zero']
        entries = [e for e in receipt['entries'] if 'sector' in e]
        assert [e['target_weight_columns_scanned_until_first_hit'] for e in entries] == sectors
        assert all(e['first_nonzero_raw_weight_basis'] is None for e in entries)
        assert all((e['unit_input'], e['unit_output']) == (27031, 5739)
                   for e in entries)
    assert n4['ambient_h4_correction_rows_zero']
    assert all(e['all_rows_zero'] for e in n2['entries'])
    assert all(e['Fhat_row'] == ['0', '0'] for r in n0['rows']
               if r['unit_input_output'] == [27031, 5739] for e in r['sectors'])
    report = {'schema': 'p06-grade12-h11-first-row-necessary-reduction-v2',
              'passed': True, 'independent_N10_full_row_replay_passed': True,
              'valid_full_grade12_selector_inference': False,
              'selected_row': [27031, 5739],
              'post_h9_source_dimension': 12,
              'first_h11_selected_row_target_rank': 1,
              'remaining_necessary_source_dimension': 11,
              'N10_raw_target_weight_columns_zero': sum(sectors),
              'N10_unrestricted_positive_control': positive,
              'ambient_h10_correction': 'N10+sN8+s²N6+s³N4+s⁴N2+s⁵N0; complete same-literal-row lower terms bind prior independent receipts',
              'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in PATHS},
              'scope': 'Scoped necessary 12→11 reduction for the homogeneous grade12 strict regular-G4 source class on common A\'. Complete ambient N10 and lower corrections vanish on this selected row. Other h11 target rows, higher heights, mixed grades and off-shell existence remain open.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
