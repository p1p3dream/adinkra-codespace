#!/usr/bin/env python3
"""Third correction-clean h13 row on the post-h11 grade12 source span."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / 'docs/11d-offshell-work/P06'
STEM = 'actual-image-curvature-fourform-grade12-'
NAMES = (
    'h13-second-row-independent-audit',
    'h13-three-row-raw-rank',
    'h13-n12-indexed-row5',
    'h13-n12-row6169-independent-audit',
    'h11-n10-row6169-independent-audit',
    'h11-lower-n8-row6169-independent-audit',
    'h11-lower-n6-row6169-independent-audit',
    'h11-lower-n4-row6169-independent-audit',
    'h11-lower-n0-four-rows-independent-audit',
)
PATHS = {name: P06 / f'{STEM}{name}.json' for name in NAMES}
N2 = P06 / 'actual-image-curvature-fourform-grade16-h3-6169-n2-independent-audit.json'
OUT = P06 / f'{STEM}h13-third-row-necessary-reduction.json'


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def determinant(a: list[list[int]]) -> int:
    return (a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1])
            - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
            + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0]))


def main() -> None:
    d = {name: json.loads(path.read_text()) for name, path in PATHS.items()}
    n2 = json.loads(N2.read_text())
    assert all(x['passed'] for x in d.values()) and n2['passed']
    raw = d['h13-three-row-raw-rank']
    assert raw['selected_rows'] == [[2452, 1641], [46241, 45673], [6169, 5739]]
    n12 = d['h13-n12-indexed-row5']
    assert n12['full_raw_target_weight_basis_zero']
    n12_audit = d['h13-n12-row6169-independent-audit']
    assert n12_audit['input_sha256'][str(PATHS['h13-n12-indexed-row5'].relative_to(ROOT))] == sha(PATHS['h13-n12-indexed-row5'])
    for item in (n12, n12_audit):
        entries = [e for e in item['entries'] if 'sector' in e]
        key = 'target_weight_columns_scanned_until_first_hit' if item is n12 else 'raw_target_weight_columns'
        assert [e[key] for e in entries] == [13286, 25932, 13286, 25932]
        assert all(e.get('first_nonzero_raw_weight_basis') is None if item is n12 else e['all_rows_zero'] for e in entries)
    for n, expected in (
            (10, [57415, 110271, 57415, 110271]),
            (8, [91345, 174762, 91345, 174762]),
            (6, [57415, 110271, 57415, 110271]),
            (4, [13286, 25932, 13286, 25932])):
        audit = d[f'h11-lower-n{n}-row6169-independent-audit'] if n != 10 else d['h11-n10-row6169-independent-audit']
        assert [e['raw_target_weight_columns'] for e in audit['entries']] == expected
        assert all(e['all_rows_zero'] for e in audit['entries'])
    n2_entries = [e for e in n2['entries'] if e['unit_input_output'] == [6169, 5739]]
    assert [e['raw_target_weight_columns'] for e in n2_entries] == [836, 1733, 836, 1733]
    assert all(e['all_rows_zero'] for e in n2_entries)
    n0_row = next(e for e in d['h11-lower-n0-four-rows-independent-audit']['rows']
                  if e['unit_input_output'] == [6169, 5739])
    assert len(n0_row['sectors']) == 2
    assert all(e['selected_Fhat_row'] == [0, 0] for e in n0_row['sectors'])
    minors = {}
    for branch in ('plus', 'minus'):
        rows = [[int(x) for x in line] for line in raw['branches'][branch]['projected_rows']]
        minor = determinant([[row[j] for j in (3, 5, 6)] for row in rows])
        assert minor == 34689634798594955685608864494506284679168000000000
        minors[branch] = str(minor)
    report = {
        'schema': 'p06-grade12-h13-third-row-necessary-reduction-v1',
        'passed': True,
        'selected_rows': [[2452, 1641], [46241, 45673], [6169, 5739]],
        'post_h11_source_dimension': 8,
        'selected_target_rank': 3,
        'remaining_necessary_source_dimension': 5,
        'three_by_three_minor_columns': [3, 5, 6],
        'three_by_three_minors': minors,
        'ambient_h12_correction': 'N12+sN10+s²N8+s³N6+s⁴N4+s⁵N2+s⁶N0; every sector on all three rows independently screened',
        'input_sha256': {str(path.relative_to(ROOT)): sha(path) for path in (*PATHS.values(), N2)},
        'scope': 'Scoped necessary 8→5 reduction from three correction-clean h13 rows in homogeneous grade12 strict regular-G4 common-parameter class. Higher heights, mixed grades and off-shell existence remain open.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
