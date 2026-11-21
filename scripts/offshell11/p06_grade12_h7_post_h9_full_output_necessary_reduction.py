#!/usr/bin/env python3
"""Bind the exact correction-clean h7 charge-one row to a 3-to-2 gate."""
from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path

from p06_grade12_h5_post_h13_global_target_rank import ROOT, P06, PATHS, residual_basis

RAW = P06 / 'actual-image-curvature-fourform-grade12-h7-post-h9-full-output-three-source-row-independent-audit.json'
H9 = P06 / 'actual-image-curvature-fourform-grade12-h9-post-h5-necessary-reduction-independent-audit.json'
TYPE = P06 / 'actual-image-curvature-fourform-grade22-h2-type768-highest-independent-audit.json'
N0 = P06 / 'actual-image-curvature-fourform-grade12-h7-full-output-n0-row0-independent-audit.json'
N2 = P06 / 'actual-image-curvature-fourform-grade12-h7-full-output-n2-row0-independent-audit.json'
N4 = P06 / 'actual-image-curvature-fourform-grade12-h7-full-output-n4-row0-independent-audit.json'
N6 = P06 / 'actual-image-curvature-fourform-grade12-h7-full-output-n6-row0-independent-audit.json'
C2 = P06 / 'actual-image-curvature-fourform-grade12-h7-full-output-n2-row0-control-independent-audit.json'
C4 = P06 / 'actual-image-curvature-fourform-grade12-h7-full-output-n4-row0-control-independent-audit.json'
C6 = P06 / 'actual-image-curvature-fourform-grade12-h7-full-output-n6-row0-control-independent-audit.json'
OUT = P06 / 'actual-image-curvature-fourform-grade12-h7-post-h9-full-output-necessary-reduction.json'
COUNT = {2: (836, 1733, 836, 1733),
         4: (13286, 25932, 13286, 25932),
         6: (57415, 110271, 57415, 110271)}
ROW = {'plus': (83816391471267840, 5643009690729185280, 5252127601459200),
       'minus': (83816391471267840, 117372563672562401280, -15756382804377600)}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def primitive(values: tuple[int, int, int]) -> list[int]:
    g = math.gcd(*values)
    return [value // g for value in values]


def main() -> None:
    receipts = {name: json.loads(path.read_text()) for name, path in
                [('raw', RAW), ('h9', H9), ('type', TYPE), ('n0', N0),
                 ('n2', N2), ('n4', N4), ('n6', N6),
                 ('c2', C2), ('c4', C4), ('c6', C6)]}
    assert all(data['passed'] for data in receipts.values())
    assert receipts['type']['all_four_raising_zero']
    for degree in (2, 4, 6):
        entries = receipts[f'n{degree}']['entries']
        assert tuple(entry['raw_target_weight_columns'] for entry in entries) == COUNT[degree]
        assert all(entry['all_rows_zero'] and entry['unit_input_output'] == [0, 32771]
                   for entry in entries)
        assert sum(COUNT[degree]) == {2: 5138, 4: 78436, 6: 335372}[degree]
        assert receipts[f'c{degree}']['passed']
    assert receipts['n0']['rows'][0]['unit_input_output'] == [0, 32771]
    assert all(sector['selected_Fhat_row'] == [0, 0]
               for sector in receipts['n0']['rows'][0]['sectors'])
    source_data = {name: json.loads(path.read_text()) for name, path in PATHS.items()}
    branches = {}
    for branch in ('plus', 'minus'):
        names, old_basis = residual_basis(source_data, branch)
        assert len(old_basis) == 5
        multiple = 9 if branch == 'plus' else 1
        basis = [old_basis[0], old_basis[2],
                 [old_basis[1][i] + multiple * old_basis[3][i]
                  for i in range(len(names))]]
        row = ROW[branch]
        assert tuple(map(int, receipts['raw']['branches'][branch]['full_fhat_row'])) == row
        assert any(row)
        first = primitive((-row[1], row[0], 0))
        second = primitive((-row[2], 0, row[0]))
        assert all(sum(row[i] * v[i] for i in range(3)) == 0 for v in (first, second))
        assert first[1] and second[2]
        branches[branch] = {
            'post_h9_source_dimension': 3,
            'literal_input_output': [0, 32771],
            'output_absolute_charge': 1,
            'target_source_scale': 256,
            'full_Fhat_T_right_Q_row': [str(value) for value in row],
            'exact_row_rank': 1,
            'necessary_remaining_dimension': 2,
            'primitive_kernel_basis_in_post_h9_coordinates': [first, second],
        }
    paths = [RAW, H9, TYPE, N0, N2, N4, N6, C2, C4, C6, *PATHS.values()]
    report = {
        'schema': 'p06-grade12-h7-post-h9-full-output-necessary-reduction-v1',
        'passed': True,
        'branches': branches,
        'ambient_h6_correction_inventory': ['N6', 's*N4', 's^2*N2', 's^3*N0'],
        'complete_raw_type768_weight_columns_checked': {'N2': 5138, 'N4': 78436, 'N6': 335372},
        'independent_unrestricted_positive_controls': [str(C2.relative_to(ROOT)),
                                                       str(C4.relative_to(ROOT)),
                                                       str(C6.relative_to(ROOT))],
        'input_sha256': {str(path.relative_to(ROOT)): sha(path)
                         for path in sorted(set(paths))},
        'scope': ('One complete ambient-correction-free non-charge-six h7 row '
                  'on the post-h9 necessary three-plane forces a further '
                  'necessary 3-to-2 source reduction in both sign branches. '
                  'The selected target is the highest total Spin9 type768; '
                  'the raw weight scans are supersets of all highest N2/N4/N6 '
                  'correction sources, independent of C_sigma or null-lattice '
                  'liftability. Other h7 rows, later heights, other physical '
                  'parameters, mixed grades and off-shell existence remain open.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
