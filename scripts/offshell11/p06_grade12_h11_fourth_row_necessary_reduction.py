#!/usr/bin/env python3
"""Fourth correction-clean h11 row on the grade12 post-h9 source span."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / 'docs/11d-offshell-work/P06'
NAMES = (
    'actual-image-curvature-fourform-grade12-h11-seven-row-raw-rank.json',
    'actual-image-curvature-fourform-grade12-h11-third-row-independent-audit.json',
    'actual-image-curvature-fourform-grade12-h11-n10-additional-indexed-row5.json',
    'actual-image-curvature-fourform-grade12-h11-n10-row6169-independent-audit.json',
    'actual-image-curvature-fourform-grade12-h11-lower-n8-indexed-row5.json',
    'actual-image-curvature-fourform-grade12-h11-lower-n8-row6169-independent-audit.json',
    'actual-image-curvature-fourform-grade12-h11-lower-n6-indexed-row5.json',
    'actual-image-curvature-fourform-grade12-h11-lower-n6-row6169-independent-audit.json',
    'actual-image-curvature-fourform-grade12-h11-lower-n4-indexed-row5.json',
    'actual-image-curvature-fourform-grade12-h11-lower-n4-row6169-independent-audit.json',
    'actual-image-curvature-fourform-grade16-h3-6169-n2-independent-audit.json',
    'actual-image-curvature-fourform-grade12-h11-lower-n0-four-rows-independent-audit.json',
)
PATHS = [P06 / name for name in NAMES]
OUT = P06 / 'actual-image-curvature-fourform-grade12-h11-fourth-row-necessary-reduction.json'


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def determinant(matrix: list[list[int]]) -> int:
    n = len(matrix)
    a = [row[:] for row in matrix]
    sign, previous = 1, 1
    for k in range(n - 1):
        if not a[k][k]:
            j = next(j for j in range(k + 1, n) if a[j][k])
            a[k], a[j] = a[j], a[k]
            sign = -sign
        pivot = a[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                numerator = a[i][j] * pivot - a[i][k] * a[k][j]
                assert numerator % previous == 0
                a[i][j] = numerator // previous
            a[i][k] = 0
        previous = pivot
    return sign * a[-1][-1]


def check_raw(receipt: dict, sectors: list[int]) -> None:
    assert receipt['passed'] and receipt['full_raw_target_weight_basis_zero']
    entries = [e for e in receipt['entries'] if 'sector' in e]
    assert [e['target_weight_columns_scanned_until_first_hit'] for e in entries] == sectors
    assert all(e['first_nonzero_raw_weight_basis'] is None for e in entries)
    assert all((e['unit_input'], e['unit_output']) == (6169, 5739) for e in entries)
    control = next(e['unrestricted_physical_tensor_positive_control']
                   for e in receipt['entries'] if 'unrestricted_physical_tensor_positive_control' in e)
    assert control['exact_row'] != ['0', '0']


def main() -> None:
    raw, third, n10, n10_audit, n8, n8_audit, n6, n6_audit, n4, n4_audit, n2, n0 = [
        json.loads(p.read_text()) for p in PATHS]
    assert all(x['passed'] for x in
               (raw, third, n10_audit, n8_audit, n6_audit, n4_audit, n2, n0))
    assert third['necessary_remaining_dimension'] == 9
    check_raw(n10, [57415, 110271, 57415, 110271])
    check_raw(n8, [91345, 174762, 91345, 174762])
    check_raw(n6, [57415, 110271, 57415, 110271])
    check_raw(n4, [13286, 25932, 13286, 25932])
    assert len(n2['entries']) == 4 and all(e['all_rows_zero']
                                           and e['unit_input_output'] == [6169, 5739]
                                           for e in n2['entries'])
    n0_row = next(e for e in n0['rows'] if e['unit_input_output'] == [6169, 5739])
    assert len(n0_row['sectors']) == 2
    assert all(e['selected_Fhat_row'] == [0, 0] for e in n0_row['sectors'])
    minors = {}
    for branch, expected in (
            ('plus', -3833535957036687910440617722244752823514886663961049827377152000000000),
            ('minus', -11500607871110063731321853166734258470544659991883149482131456000000000)):
        rows = [[int(v) for v in raw['branches'][branch]['projected_rows'][i]]
                for i in (1, 2, 4, 5)]
        minor = determinant([[r[j] for j in (0, 3, 10, 11)] for r in rows])
        assert minor == expected
        minors[branch] = str(minor)
    report = {'schema': 'p06-grade12-h11-fourth-row-necessary-reduction-v1',
              'passed': True,
              'selected_rows': [[27031, 5739], [2452, 1641], [46241, 45673],
                                [6169, 5739]],
              'post_h9_source_dimension': 12, 'selected_target_rank': 4,
              'remaining_necessary_source_dimension': 8,
              'four_by_four_minor_columns': [0, 3, 10, 11],
              'four_by_four_minors': minors,
              'ambient_h10_correction': 'N10+sN8+s²N6+s³N4+s⁴N2+s⁵N0; every sector on all four selected rows is independently screened',
              'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in PATHS},
              'scope': 'Scoped necessary 12→8 reduction from four correction-clean h11 rows in the homogeneous grade12 strict regular-G4 common-parameter class. Higher heights, mixed grades and off-shell existence remain open.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
