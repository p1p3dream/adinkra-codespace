#!/usr/bin/env python3
"""Second correction-clean h11 row on the grade12 post-h9 source span."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / 'docs/11d-offshell-work/P06'
NAMES = (
    'actual-image-curvature-fourform-grade12-h11-seven-row-raw-rank.json',
    'actual-image-curvature-fourform-grade12-h11-first-row-independent-audit.json',
    'actual-image-curvature-fourform-grade12-h11-n10-additional-indexed-row4.json',
    'actual-image-curvature-fourform-grade12-h11-n10-row46241-independent-audit.json',
    'actual-image-curvature-fourform-grade12-h11-lower-n8-indexed-row4.json',
    'actual-image-curvature-fourform-grade12-h11-lower-n8-row46241-independent-audit.json',
    'actual-image-curvature-fourform-grade12-h11-lower-n6-indexed-row4.json',
    'actual-image-curvature-fourform-grade12-h11-lower-n6-row46241-independent-audit.json',
    'actual-image-curvature-fourform-grade12-h11-lower-n4-indexed-row4.json',
    'actual-image-curvature-fourform-grade12-h11-lower-n4-row46241-independent-audit.json',
    'actual-image-curvature-fourform-grade12-h3-new-rows-n2-independent-audit.json',
    'actual-image-curvature-fourform-grade12-h11-lower-n0-four-rows-independent-audit.json',
)
PATHS = [P06 / name for name in NAMES]
OUT = P06 / 'actual-image-curvature-fourform-grade12-h11-second-row-necessary-reduction.json'


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_raw(receipt: dict, sectors: list[int]) -> None:
    assert receipt['passed'] and receipt['full_raw_target_weight_basis_zero']
    entries = [e for e in receipt['entries'] if 'sector' in e]
    assert [e['target_weight_columns_scanned_until_first_hit'] for e in entries] == sectors
    assert all(e['first_nonzero_raw_weight_basis'] is None for e in entries)
    assert all((e['unit_input'], e['unit_output']) == (46241, 45673) for e in entries)
    control = next(e['unrestricted_physical_tensor_positive_control']
                   for e in receipt['entries'] if 'unrestricted_physical_tensor_positive_control' in e)
    assert control['exact_row'] != ['0', '0']


def main() -> None:
    raw, first, n10, n10_audit, n8, n8_audit, n6, n6_audit, n4, n4_audit, n2, n0 = [
        json.loads(path.read_text()) for path in PATHS]
    assert all(x['passed'] for x in
               (raw, first, n10_audit, n8_audit, n6_audit, n4_audit, n2, n0))
    assert first['remaining_necessary_source_dimension'] == 11
    check_raw(n10, [57415, 110271, 57415, 110271])
    check_raw(n8, [91345, 174762, 91345, 174762])
    check_raw(n6, [57415, 110271, 57415, 110271])
    check_raw(n4, [13286, 25932, 13286, 25932])
    assert all(e['all_rows_zero'] for e in n2['entries']
               if e['unit_input_output'] == [46241, 45673])
    assert sum(e['unit_input_output'] == [46241, 45673] for e in n2['entries']) == 4
    n0_row = next(e for e in n0['rows']
                  if e['unit_input_output'] == [46241, 45673])
    assert len(n0_row['sectors']) == 2
    assert all(e['selected_Fhat_row'] == [0, 0] for e in n0_row['sectors'])
    minors = {}
    for branch in ('plus', 'minus'):
        projected = [[int(v) for v in row]
                     for row in raw['branches'][branch]['projected_rows']]
        a, b = projected[1], projected[4]
        minor = a[0] * b[10] - a[10] * b[0]
        assert minor == 182272025248821013259598195326976000
        minors[branch] = str(minor)
    report = {'schema': 'p06-grade12-h11-second-row-necessary-reduction-v1',
              'passed': True, 'selected_rows': [[27031, 5739], [46241, 45673]],
              'post_h9_source_dimension': 12, 'selected_target_rank': 2,
              'remaining_necessary_source_dimension': 10,
              'two_by_two_minor_columns': [0, 10],
              'two_by_two_minors': minors,
              'ambient_h10_correction': 'N10+sN8+s²N6+s³N4+s⁴N2+s⁵N0; every sector on both selected rows is independently screened',
              'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in PATHS},
              'scope': 'Scoped necessary 12→10 reduction from two correction-clean h11 rows in the homogeneous grade12 strict regular-G4 common-parameter class. Remaining h11 rows, higher heights, mixed grades and off-shell existence are open.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
