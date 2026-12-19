#!/usr/bin/env python3
"""Third correction-clean h11 row on the grade12 post-h9 source span."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / 'docs/11d-offshell-work/P06'
NAMES = (
    'actual-image-curvature-fourform-grade12-h11-seven-row-raw-rank.json',
    'actual-image-curvature-fourform-grade12-h11-second-row-independent-audit.json',
    'actual-image-curvature-fourform-grade12-h11-n10-additional-indexed-row3.json',
    'actual-image-curvature-fourform-grade12-h11-n10-row2452-independent-audit.json',
    'actual-image-curvature-fourform-grade12-h11-lower-n8-indexed-row3.json',
    'actual-image-curvature-fourform-grade12-h11-lower-n8-row2452-independent-audit.json',
    'actual-image-curvature-fourform-grade12-h11-lower-n6-indexed-row3.json',
    'actual-image-curvature-fourform-grade12-h11-lower-n6-row2452-independent-audit.json',
    'actual-image-curvature-fourform-grade12-h11-lower-n4-indexed-row3.json',
    'actual-image-curvature-fourform-grade12-h11-lower-n4-row2452-independent-audit.json',
    'actual-image-curvature-fourform-grade12-h11-lower-n2-row2452-independent-audit.json',
    'actual-image-curvature-fourform-grade12-h11-lower-n0-four-rows-independent-audit.json',
)
PATHS = [P06 / name for name in NAMES]
OUT = P06 / 'actual-image-curvature-fourform-grade12-h11-third-row-necessary-reduction.json'


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def determinant3(a: list[list[int]]) -> int:
    return (a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1])
            - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
            + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0]))


def check_raw(receipt: dict, sectors: list[int]) -> None:
    assert receipt['passed'] and receipt['full_raw_target_weight_basis_zero']
    entries = [e for e in receipt['entries'] if 'sector' in e]
    assert [e['target_weight_columns_scanned_until_first_hit'] for e in entries] == sectors
    assert all(e['first_nonzero_raw_weight_basis'] is None for e in entries)
    assert all((e['unit_input'], e['unit_output']) == (2452, 1641) for e in entries)
    control = next(e['unrestricted_physical_tensor_positive_control']
                   for e in receipt['entries'] if 'unrestricted_physical_tensor_positive_control' in e)
    assert control['exact_row'] != ['0', '0']


def main() -> None:
    raw, second, n10, n10_audit, n8, n8_audit, n6, n6_audit, n4, n4_audit, n2, n0 = [
        json.loads(p.read_text()) for p in PATHS]
    assert all(x['passed'] for x in
               (raw, second, n10_audit, n8_audit, n6_audit, n4_audit, n2, n0))
    assert second['remaining_necessary_source_dimension'] == 10
    check_raw(n10, [57415, 110271, 57415, 110271])
    check_raw(n8, [91345, 174762, 91345, 174762])
    check_raw(n6, [57415, 110271, 57415, 110271])
    check_raw(n4, [13286, 25932, 13286, 25932])
    assert len(n2['entries']) == 4 and all(e['all_rows_zero']
                                           and e['unit_input_output'] == [2452, 1641]
                                           for e in n2['entries'])
    n0_row = next(e for e in n0['rows'] if e['unit_input_output'] == [2452, 1641])
    assert len(n0_row['sectors']) == 2
    assert all(e['selected_Fhat_row'] == [0, 0] for e in n0_row['sectors'])
    minors = {}
    for branch, expected in (
            ('plus', 1481376232457393148414942906847539001588029849600000),
            ('minus', 4444128697372179445244828720542617004764089548800000)):
        rows = [[int(v) for v in raw['branches'][branch]['projected_rows'][i]]
                for i in (1, 4, 2)]
        minor = determinant3([[r[j] for j in (0, 3, 10)] for r in rows])
        assert minor == expected
        minors[branch] = str(minor)
    report = {'schema': 'p06-grade12-h11-third-row-necessary-reduction-v1',
              'passed': True, 'selected_rows': [[27031, 5739], [46241, 45673],
                                                [2452, 1641]],
              'post_h9_source_dimension': 12, 'selected_target_rank': 3,
              'remaining_necessary_source_dimension': 9,
              'three_by_three_minor_columns': [0, 3, 10],
              'three_by_three_minors': minors,
              'ambient_h10_correction': 'N10+sN8+s²N6+s³N4+s⁴N2+s⁵N0; every sector on all three selected rows is independently screened',
              'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in PATHS},
              'scope': 'Scoped necessary 12→9 reduction from three correction-clean h11 rows in the homogeneous grade12 strict regular-G4 common-parameter class. The fourth independent raw h11 row, higher heights, mixed grades and off-shell existence are open.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
