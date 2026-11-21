#!/usr/bin/env python3
"""Bind two complete ambient-correction-free grade12 h7 rows."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / 'docs/11d-offshell-work/P06'
FIRST = P06 / 'actual-image-curvature-fourform-grade12-h7-post-h9-full-output-necessary-reduction.json'
FIRST_INDEPENDENT = P06 / 'actual-image-curvature-fourform-grade12-h7-full-output-necessary-independent-audit.json'
SECOND_RAW = P06 / 'actual-image-curvature-fourform-grade12-h7-post-h9-full-output-second-three-source-row-independent-audit.json'
SECOND_SOURCE = P06 / 'actual-image-curvature-fourform-grade12-h7-post-h9-full-output-second-three-source-row.json'
FIRST_SOURCE = P06 / 'actual-image-curvature-fourform-grade12-h7-post-h9-full-output-three-source-row.json'
MANIFEST = P06 / 'actual-image-curvature-fourform-grade12-h7-twelve-source-manifest.json'
TYPE = P06 / 'actual-image-curvature-fourform-grade22-h2-type768-highest-independent-audit.json'
N = {
    0: P06 / 'actual-image-curvature-fourform-grade12-h7-full-output-n0-row0-second-independent-audit.json',
    2: P06 / 'actual-image-curvature-fourform-grade12-h7-full-output-n2-row0-second-independent-audit.json',
    4: P06 / 'actual-image-curvature-fourform-grade12-h7-full-output-n4-row0-second-independent-audit.json',
    6: P06 / 'actual-image-curvature-fourform-grade12-h7-full-output-n6-row0-second-independent-audit.json',
}
CONTROL = {
    2: P06 / 'actual-image-curvature-fourform-grade12-h7-full-output-n2-row0-second-control-independent-audit.json',
    4: P06 / 'actual-image-curvature-fourform-grade12-h7-full-output-n4-row0-second-control-independent-audit.json',
    6: P06 / 'actual-image-curvature-fourform-grade12-h7-full-output-n6-row0-second-control-independent-audit.json',
}
OUT = P06 / 'actual-image-curvature-fourform-grade12-h7-post-h9-two-row-full-output-necessary.json'
COUNT = {2: (836, 1733, 836, 1733),
         4: (13286, 25932, 13286, 25932),
         6: (57415, 110271, 57415, 110271)}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def coords(entry: dict) -> list[int]:
    return ([entry['q2_combination_multiplier'],
             entry['remaining_geometric_q2_coefficient']]
            + [value for _, value in entry['other_scaled_geometric_coefficients']])


def main() -> None:
    paths = [FIRST, FIRST_INDEPENDENT, SECOND_RAW, SECOND_SOURCE,
             FIRST_SOURCE, MANIFEST, TYPE, *N.values(), *CONTROL.values()]
    data = {path: json.loads(path.read_text()) for path in paths}
    assert all(value['passed'] for value in data.values())
    assert data[TYPE]['all_four_raising_zero']
    assert len(data[MANIFEST]['entries']) == 12
    assert data[N[0]]['rows'][0]['unit_input_output'] == [0, 296]
    assert all(sector['selected_Fhat_row'] == [0, 0]
               for sector in data[N[0]]['rows'][0]['sectors'])
    for degree in (2, 4, 6):
        entries = data[N[degree]]['entries']
        assert tuple(item['raw_target_weight_columns'] for item in entries) == COUNT[degree]
        assert all(item['all_rows_zero'] and item['unit_input_output'] == [0, 296]
                   for item in entries)
        assert data[CONTROL[degree]]['passed']
    branches = {}
    for branch in ('plus', 'minus'):
        first = list(map(int, data[FIRST]['branches'][branch]['full_Fhat_T_right_Q_row']))
        second = list(map(int, data[SECOND_RAW]['branches'][branch]['full_fhat_row']))
        assert second == list(map(int, data[SECOND_SOURCE]['branches'][branch]['full_fhat_target_row']))
        assert first[0] and second[1] and second[0] == second[2] == 0
        line = data[FIRST]['branches'][branch]['primitive_kernel_basis_in_post_h9_coordinates'][1]
        assert line[1] == 0 and line[2] > 0
        assert sum(first[i] * line[i] for i in range(3)) == 0
        assert sum(second[i] * line[i] for i in range(3)) == 0
        first_source = data[FIRST_SOURCE]['branches'][branch]['source_decompositions']
        second_source = data[SECOND_SOURCE]['branches'][branch]['source_decompositions']
        assert first_source == second_source
        jet_coords = [sum(line[i] * coords(first_source[i])[j] for i in range(3))
                      for j in range(5)]
        assert jet_coords == [0] * 5
        branches[branch] = {
            'literal_input_outputs': [[0, 32771], [0, 296]],
            'target_source_scale': 256,
            'two_full_Fhat_T_right_Q_rows': [[str(x) for x in first],
                                            [str(x) for x in second]],
            'nonzero_two_by_two_minor_columns_0_1': str(first[0] * second[1]),
            'exact_row_rank': 2,
            'post_h9_dimension': 3,
            'necessary_remaining_dimension': 1,
            'primitive_survivor_in_post_h9_coordinates': line,
            'complete_h7_source_jet_coordinates_on_survivor': jet_coords,
        }
    report = {
        'schema': 'p06-grade12-h7-post-h9-two-row-full-output-necessary-v1',
        'passed': True,
        'branches': branches,
        'ambient_h6_correction_inventory': ['N6', 's*N4', 's^2*N2', 's^3*N0'],
        'second_row_complete_raw_type768_weight_columns':
            {f'N{degree}': sum(COUNT[degree]) for degree in (2, 4, 6)},
        'second_row_unrestricted_positive_controls':
            [str(CONTROL[degree].relative_to(ROOT)) for degree in (2, 4, 6)],
        'input_sha256': {str(path.relative_to(ROOT)): sha(path) for path in sorted(paths)},
        'scope': ('Two independently checked full-output h7 rows on the post-h9 '
                  'necessary three-plane give an exact rank-two necessary gate in '
                  'both sign branches. The one-dimensional remaining line has zero '
                  'complete h7 source jet. The raw N2/N4/N6 scans cover all ambient '
                  'type768 target-weight columns and do not use C_sigma or null-DVR '
                  'liftability. The next nonzero h9 full-output raw row requires its '
                  'own complete ambient h8 correction audit. Other physical parameters, '
                  'mixed grades, poles and off-shell existence remain open.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
