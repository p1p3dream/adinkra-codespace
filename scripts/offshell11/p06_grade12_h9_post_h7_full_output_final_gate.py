#!/usr/bin/env python3
"""Bind the final conditional grade12 h9 full-output row and ambient h8 screen."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / 'docs/11d-offshell-work/P06'
FULL = P06 / 'actual-image-curvature-fourform-grade12-full29-stream-rank.json'
FULL_INDEPENDENT = P06 / 'actual-image-curvature-fourform-grade12-full29-stream-independent-audit.json'
GATES = [
    P06 / 'actual-image-curvature-fourform-grade12-q5-h1-independent-audit.json',
    P06 / 'actual-image-curvature-fourform-grade12-h3-necessary-independent-audit.json',
    P06 / 'actual-image-curvature-fourform-grade12-h5-necessary-independent-audit.json',
    P06 / 'actual-image-curvature-fourform-grade12-h7-necessary-independent-audit.json',
    P06 / 'actual-image-curvature-fourform-grade12-h9-necessary-independent-audit.json',
    P06 / 'actual-image-curvature-fourform-grade12-h11-fourth-row-independent-audit.json',
    P06 / 'actual-image-curvature-fourform-grade12-h13-third-row-independent-audit.json',
    P06 / 'actual-image-curvature-fourform-grade12-h5-post-h13-necessary-reduction-independent-audit.json',
    P06 / 'actual-image-curvature-fourform-grade12-h9-post-h5-necessary-reduction-independent-audit.json',
]
H7 = P06 / 'actual-image-curvature-fourform-grade12-h7-post-h9-two-row-full-output-necessary-independent-audit.json'
H7_PRODUCER = P06 / 'actual-image-curvature-fourform-grade12-h7-post-h9-two-row-full-output-necessary.json'
RAW = P06 / 'actual-image-curvature-fourform-grade12-h9-conditional-h7-line-full-output-independent-audit.json'
RAW_PRODUCER = P06 / 'actual-image-curvature-fourform-grade12-h9-conditional-h7-line-full-output-canary.json'
TYPE = P06 / 'actual-image-curvature-fourform-grade22-h2-type768-highest-independent-audit.json'
N = {degree: P06 / f'actual-image-curvature-fourform-grade12-h9-post-h7-n{degree}-row0-independent-audit.json'
     for degree in (0, 2, 4, 6, 8)}
CONTROL = {degree: P06 / f'actual-image-curvature-fourform-grade12-h9-post-h7-n{degree}-row0-control-independent-audit.json'
           for degree in (2, 4, 6, 8)}
OUT = P06 / 'actual-image-curvature-fourform-grade12-h9-post-h7-full-output-final-gate.json'
COUNT = {2: (836, 1733, 836, 1733),
         4: (13286, 25932, 13286, 25932),
         6: (57415, 110271, 57415, 110271),
         8: (91345, 174762, 91345, 174762)}
EXPECTED = {'plus': 2737574523798752644300800,
            'minus': 10988746490035816523366400}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    paths = [FULL, FULL_INDEPENDENT, *GATES, H7, H7_PRODUCER, RAW, RAW_PRODUCER,
             TYPE, *N.values(), *CONTROL.values()]
    data = {path: json.loads(path.read_text()) for path in paths}
    assert all(value['passed'] for value in data.values())
    assert data[FULL]['complete_strict_regular_source_family']
    assert len(data[FULL]['ordered_columns']) == 29
    for branch in ('plus', 'minus'):
        assert data[FULL]['branches'][branch]['C_rank'] == 3
        assert data[FULL]['branches'][branch]['C_kernel_dimension'] == 26
        assert data[GATES[0]]['C_kernel_q5_projection'][branch]['minor'] == 27000
        for index, before, after, before_key, after_key in (
            (1, 23, 19, 'h1_residual_dimension', 'necessary_dimension_after_h3'),
            (2, 19, 16, 'h3_residual_dimension', 'necessary_dimension_after_h5'),
            (3, 16, 14, 'post_h5_dimension', 'necessary_dimension_after_h7'),
            (4, 14, 12, 'post_h7_dimension', 'necessary_dimension_after_h9'),
        ):
            record = data[GATES[index]]['branches'][branch]
            assert record[before_key] == before and record[after_key] == after
        assert data[GATES[5]]['necessary_remaining_dimension'] == 8
        assert data[GATES[6]]['necessary_remaining_dimension'] == 5
        assert data[GATES[7]]['necessary_source_dimension'] == {'before': 5, 'after': 4}
        assert data[GATES[8]]['necessary_source_dimension'] == {'before': 4, 'after': 3}
        assert data[H7]['necessary_remaining_dimension'] == 1
    assert data[TYPE]['all_four_raising_zero']
    assert data[N[0]]['rows'][0]['unit_input_output'] == [0, 2]
    assert all(sector['selected_Fhat_row'] == [0, 0]
               for sector in data[N[0]]['rows'][0]['sectors'])
    for degree in (2, 4, 6, 8):
        entries = data[N[degree]]['entries']
        assert tuple(item['raw_target_weight_columns'] for item in entries) == COUNT[degree]
        assert all(item['all_rows_zero'] and item['unit_input_output'] == [0, 2]
                   for item in entries)
        assert data[CONTROL[degree]]['passed']
    assert data[RAW_PRODUCER]['complete_fhat_reverse_row_for_output2'] == [[2, 660]]
    assert data[RAW_PRODUCER]['right_q_action_on_literal_vacuum'] == [[32768, -1]]
    branches = {}
    for branch in ('plus', 'minus'):
        line = data[H7_PRODUCER]['branches'][branch]['primitive_survivor_in_post_h9_coordinates']
        assert data[H7_PRODUCER]['branches'][branch]['complete_h7_source_jet_coordinates_on_survivor'] == [0] * 5
        raw = data[RAW_PRODUCER]['branches'][branch]
        assert raw['line_in_post_h9_source_coordinates'] == line
        value = int(raw['raw_target_cell_common_1024_scale'])
        assert value == EXPECTED[branch]
        # The independent replay checks the same branch value and source line.
        independent = data[RAW]['branches'][branch]
        assert int(independent['raw_full_fhat_cell_common_1024_scale']) == value
        assert independent['conditional_line'] == line
        branches[branch] = {
            'post_h7_necessary_dimension': 1,
            'primitive_source_line_in_post_h9_coordinates': line,
            'h7_source_jet_zero': True,
            'literal_input_output': [0, 2],
            'h9_raw_target_common_1024_scale': str(value),
            'complete_ambient_h8_correction_row_zero': True,
            'necessary_remaining_source_dimension': 0,
        }
    report = {
        'schema': 'p06-grade12-h9-post-h7-full-output-final-gate-v1',
        'passed': True,
        'complete_strict_regular_source_columns': 29,
        'generic_nonnull_C_kernel_dimension_both_branches': 26,
        'necessary_source_dimension_chain': [26, 23, 19, 16, 14, 12, 8,
                                             5, 4, 3, 1, 0],
        'prior_independent_necessary_gates_in_order':
            [str(path.relative_to(ROOT)) for path in GATES] + [str(H7.relative_to(ROOT))],
        'branches': branches,
        'ambient_h8_correction_inventory': ['N8', 's*N6', 's^2*N4', 's^3*N2', 's^4*N0'],
        'complete_raw_type768_weight_columns_checked':
            {f'N{degree}': sum(COUNT[degree]) for degree in (2, 4, 6, 8)},
        'independent_unrestricted_positive_controls':
            [str(CONTROL[degree].relative_to(ROOT)) for degree in (2, 4, 6, 8)],
        'input_sha256': {str(path.relative_to(ROOT)): sha(path) for path in sorted(paths)},
        'scope': ('Within the complete 29-channel homogeneous grade-12 strict '
                  'regular-G4 source family, and the common physical-84 parameter '
                  "A'=w1 wedge(v2 wedge v3 wedge v4), the independent first-selector "
                  'necessary gates leave one line after h7. Its full-output h9 '
                  'row is nonzero while the complete ambient h8 type768 correction '
                  'image is zero on that row, so the selector-compatible source '
                  'space is zero in both sign branches. This excludes this scoped '
                  'family only. Mixed grades, poles, changed parents, other source '
                  'categories and off-shell existence are not decided.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
