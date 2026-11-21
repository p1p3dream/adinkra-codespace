#!/usr/bin/env python3
"""Second correction-clean h13 row on the post-h11 grade12 source span."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / 'docs/11d-offshell-work/P06'
STEM = 'actual-image-curvature-fourform-grade12-'
NAMES = (
    'h13-first-row-independent-audit',
    'h13-three-row-raw-rank',
    'h13-n12-indexed-row4',
    'h13-n12-row46241-independent-audit',
    'h11-n10-row46241-independent-audit',
    'h11-lower-n8-row46241-independent-audit',
    'h11-lower-n6-row46241-independent-audit',
    'h11-lower-n4-row46241-independent-audit',
    'h3-new-rows-n2-independent-audit',
    'h11-lower-n0-four-rows-independent-audit',
)
PATHS = {name: P06 / f'{STEM}{name}.json' for name in NAMES}
OUT = P06 / f'{STEM}h13-second-row-necessary-reduction.json'


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    d = {name: json.loads(path.read_text()) for name, path in PATHS.items()}
    assert all(x['passed'] for x in d.values())
    raw = d['h13-three-row-raw-rank']
    assert raw['selected_rows'][:2] == [[2452, 1641], [46241, 45673]]
    n12 = d['h13-n12-indexed-row4']
    assert n12['full_raw_target_weight_basis_zero']
    n12_audit = d['h13-n12-row46241-independent-audit']
    assert n12_audit['input_sha256'][str(PATHS['h13-n12-indexed-row4'].relative_to(ROOT))] == sha(PATHS['h13-n12-indexed-row4'])
    expected = [13286, 25932, 13286, 25932]
    for item in (n12, n12_audit):
        entries = [e for e in item['entries'] if 'sector' in e]
        key = 'target_weight_columns_scanned_until_first_hit' if item is n12 else 'raw_target_weight_columns'
        assert [e[key] for e in entries] == expected
        assert all(e.get('first_nonzero_raw_weight_basis') is None if item is n12 else e['all_rows_zero'] for e in entries)
    for n, counts in (
            (10, [57415, 110271, 57415, 110271]),
            (8, [91345, 174762, 91345, 174762]),
            (6, [57415, 110271, 57415, 110271]),
            (4, [13286, 25932, 13286, 25932])):
        audit = d[f'h11-lower-n{n}-row46241-independent-audit'] if n != 10 else d['h11-n10-row46241-independent-audit']
        assert [e['raw_target_weight_columns'] for e in audit['entries']] == counts
        assert all(e['all_rows_zero'] for e in audit['entries'])
    n2_entries = [e for e in d['h3-new-rows-n2-independent-audit']['entries']
                  if e['unit_input_output'] == [46241, 45673]]
    assert [e['raw_target_weight_columns'] for e in n2_entries] == [836, 1733, 836, 1733]
    assert all(e['all_rows_zero'] for e in n2_entries)
    n0_row = next(e for e in d['h11-lower-n0-four-rows-independent-audit']['rows']
                  if e['unit_input_output'] == [46241, 45673])
    assert len(n0_row['sectors']) == 2
    assert all(e['selected_Fhat_row'] == [0, 0] for e in n0_row['sectors'])
    minors = {}
    for branch in ('plus', 'minus'):
        rows = [[int(x) for x in line] for line in raw['branches'][branch]['projected_rows'][:2]]
        minor = rows[0][3] * rows[1][5] - rows[0][5] * rows[1][3]
        assert minor == 156536223902488961180762112000000
        minors[branch] = str(minor)
    report = {
        'schema': 'p06-grade12-h13-second-row-necessary-reduction-v1',
        'passed': True,
        'selected_rows': [[2452, 1641], [46241, 45673]],
        'post_h11_source_dimension': 8,
        'selected_target_rank': 2,
        'remaining_necessary_source_dimension': 6,
        'two_by_two_minor_columns': [3, 5],
        'two_by_two_minors': minors,
        'ambient_h12_correction': 'N12+sN10+s²N8+s³N6+s⁴N4+s⁵N2+s⁶N0; every sector on both rows independently screened',
        'input_sha256': {str(path.relative_to(ROOT)): sha(path) for path in PATHS.values()},
        'scope': 'Scoped necessary 8→6 reduction from two correction-clean h13 rows in homogeneous grade12 strict regular-G4 common-parameter class. Third h13 row, higher heights, mixed grades and off-shell existence remain open.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
