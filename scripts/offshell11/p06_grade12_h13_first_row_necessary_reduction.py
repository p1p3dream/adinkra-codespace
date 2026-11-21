#!/usr/bin/env python3
"""Conditional grade-12 h13 row after four correction-clean h11 rows."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

from p06_grade18_geometric_stream_rank import nullspace

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / 'docs/11d-offshell-work/P06'
PREFIX = 'actual-image-curvature-fourform-grade12-'
NAMES = (
    'full29-stream-rank',
    'h3-six-source-dual-target-preflight',
    'h5-seven-source-dual-target-preflight',
    'h7-twelve-source-dual-target-preflight',
    'h9-fourteen-source-dual-target-preflight',
    'h11-twelve-source-dual-target-preflight',
    'h11-additional-source-dual-target-preflight',
    'h11-fourth-row-independent-audit',
    'h13-thirteen-formal-source-manifest',
    'h13-thirteen-source-dual-target-preflight',
    'h13-row2452-independent-audit',
    'h13-n12-indexed-row3',
    'h13-n12-row2452-independent-audit',
    'h11-n10-row2452-independent-audit',
    'h11-lower-n8-row2452-independent-audit',
    'h11-lower-n6-row2452-independent-audit',
    'h11-lower-n4-row2452-independent-audit',
    'h11-lower-n2-row2452-independent-audit',
    'h11-lower-n0-four-rows-independent-audit',
)
PATHS = {name: P06 / f'{PREFIX}{name}.json' for name in NAMES}
OUT = P06 / f'{PREFIX}h13-first-row-necessary-reduction.json'


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def source_row(entry: dict, names: list[str]) -> list[int]:
    result = [0] * len(names)
    for name, value in entry['source_values'].items():
        result[names.index(name)] = int(value)
    return result


def check_raw(receipt: dict) -> None:
    assert receipt['passed'] and receipt['full_raw_target_weight_basis_zero']
    sectors = [e for e in receipt['entries'] if 'sector' in e]
    assert [e['target_weight_columns_scanned_until_first_hit'] for e in sectors] == [13286, 25932, 13286, 25932]
    assert all(e['first_nonzero_raw_weight_basis'] is None and
               (e['unit_input'], e['unit_output']) == (2452, 1641)
               for e in sectors)
    control = next(e['unrestricted_physical_tensor_positive_control']
                   for e in receipt['entries']
                   if 'unrestricted_physical_tensor_positive_control' in e)
    assert control['exact_row'] != ['0', '0']


def main() -> None:
    d = {name: json.loads(path.read_text()) for name, path in PATHS.items()}
    assert all(item['passed'] for item in d.values())
    assert d['h11-fourth-row-independent-audit']['necessary_remaining_dimension'] == 8
    assert d['h13-row2452-independent-audit']['passed']
    assert d['h13-row2452-independent-audit']['primary_sha256'] == sha(PATHS['h13-thirteen-source-dual-target-preflight'])
    assert all(d['h13-row2452-independent-audit']['branches'][b]['selected_h13_row_rank'] == 1
               for b in ('plus', 'minus'))
    assert d['h13-thirteen-formal-source-manifest']['passed']
    assert d['h13-thirteen-source-dual-target-preflight']['rows'][2]['input'] == 2452
    assert d['h13-thirteen-source-dual-target-preflight']['rows'][2]['output'] == 1641
    check_raw(d['h13-n12-indexed-row3'])
    n12_audit = d['h13-n12-row2452-independent-audit']
    assert n12_audit['input_sha256'][str(PATHS['h13-n12-indexed-row3'].relative_to(ROOT))] == sha(PATHS['h13-n12-indexed-row3'])
    assert [e['raw_target_weight_columns'] for e in n12_audit['entries']] == [13286, 25932, 13286, 25932]
    assert all(e['all_rows_zero'] for e in n12_audit['entries'])
    for n, expected in (
            (10, [57415, 110271, 57415, 110271]),
            (8, [91345, 174762, 91345, 174762]),
            (6, [57415, 110271, 57415, 110271]),
            (4, [13286, 25932, 13286, 25932]),
            (2, [836, 1733, 836, 1733])):
        audit = d[f'h11-lower-n{n}-row2452-independent-audit'] if n != 10 else d['h11-n10-row2452-independent-audit']
        assert [e['raw_target_weight_columns'] for e in audit['entries']] == expected
        assert all(e['all_rows_zero'] for e in audit['entries'])
    n0_row = next(e for e in d['h11-lower-n0-four-rows-independent-audit']['rows']
                  if e['unit_input_output'] == [2452, 1641])
    assert len(n0_row['sectors']) == 2
    assert all(e['selected_Fhat_row'] == [0, 0] for e in n0_row['sectors'])
    names = d['full29-stream-rank']['ordered_columns']
    h3 = d['h3-six-source-dual-target-preflight']['rows']
    h5 = d['h5-seven-source-dual-target-preflight']['rows']
    h7 = d['h7-twelve-source-dual-target-preflight']['rows']
    h9 = d['h9-fourteen-source-dual-target-preflight']['rows']
    h11 = d['h11-twelve-source-dual-target-preflight']['rows']
    h11_extra = d['h11-additional-source-dual-target-preflight']['rows']
    h13 = d['h13-thirteen-source-dual-target-preflight']['rows']
    assert [(e['input'], e['output']) for e in [h11[1], h11_extra[0], h11_extra[2], h11_extra[3]]] == [
        (27031, 5739), (2452, 1641), (46241, 45673), (6169, 5739)]
    projections = {}
    for branch in ('plus', 'minus'):
        equations = [e['row'] for e in d['full29-stream-rank']['branches'][branch]['C_witnesses']]
        for i in (26, 27, 28):
            unit = [0] * 29
            unit[i] = 1
            equations.append(unit)
        equations.extend(source_row(e, names) for e in h3[:4] + h5[:3] + h7[:2] + h9[:2])
        equations.extend(source_row(e, names) for e in
                         (h11[1], h11_extra[0], h11_extra[2], h11_extra[3]))
        basis = nullspace(equations, 29)
        assert len(basis) == 8
        row = source_row(h13[2], names)
        projected = [sum(x * y for x, y in zip(row, vector)) for vector in basis]
        assert projected == [0, 0, 0, -71872772235264000,
                             0, 0, 35936386117632000, 0]
        projections[branch] = [str(x) for x in projected]
    report = {
        'schema': 'p06-grade12-h13-first-row-necessary-reduction-v1',
        'passed': True,
        'source_dimension_after_four_h11_rows': 8,
        'selected_row': [2452, 1641],
        'selected_target_rank': 1,
        'remaining_necessary_source_dimension': 7,
        'projected_target_rows': projections,
        'ambient_h12_correction': 'N12+sN10+s²N8+s³N6+s⁴N4+s⁵N2+s⁶N0',
        'input_sha256': {str(path.relative_to(ROOT)): sha(path)
                         for path in PATHS.values()},
        'scope': 'Scoped necessary 8→7 reduction at one independently audited h13 row in homogeneous grade12 strict regular-G4 common-parameter class; further h13 rows and all higher heights remain open.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
