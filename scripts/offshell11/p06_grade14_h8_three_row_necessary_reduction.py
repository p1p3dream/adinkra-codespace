#!/usr/bin/env python3
"""Producer certificate for three correction-free grade14 h8 selector rows."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

from p06_grade18_geometric_stream_rank import nullspace, rref

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / 'docs/11d-offshell-work/P06'
H6 = P06 / 'actual-image-curvature-fourform-grade14-h6-three-row-necessary-reduction.json'
RAW = P06 / 'actual-image-curvature-fourform-grade14-h8-global-raw-rank3.json'
GEO = P06 / 'actual-image-curvature-fourform-grade14-h8-four-geometric-global-rank.json'
GEOROW = P06 / 'actual-image-curvature-fourform-grade14-h8-geometric-selected-row-replay.json'
DUAL = P06 / 'actual-image-curvature-fourform-grade14-h8-q1-dual-target-probe.json'
FORWARD = P06 / 'actual-image-curvature-fourform-grade14-h8-q1extra-forward-dual-crosscheck.json'
W7 = P06 / 'actual-image-selector-n7-radial-wedge-audit.json'
CONTROLS = P06 / 'actual-image-selector-grade14-h8-new-row-positive-controls.json'
N1 = P06 / 'actual-image-selector-grade14-h8-n1-row2452-1641.json'
N3 = P06 / 'actual-image-selector-grade14-h8-n3-row2452-1641.json'
N5 = P06 / 'actual-image-selector-grade14-h8-n5-indexed-row6-early.json'
N7 = [P06 / f'actual-image-selector-grade14-h8-n7-indexed-row{i}-early.json' for i in (5, 6, 7)]
OUT = P06 / 'actual-image-curvature-fourform-grade14-h8-three-row-necessary-reduction.json'


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    paths = [H6, RAW, GEO, GEOROW, DUAL, FORWARD, W7, CONTROLS, N1, N3, N5, *N7]
    docs = {path: json.loads(path.read_text()) for path in paths}
    assert all(doc['passed'] for doc in docs.values())
    h6, raw, geo, dual = (docs[path] for path in (H6, RAW, GEO, DUAL))
    assert raw['complete_five_source_global_raw_target_rank'] == 3
    assert geo['global_raw_target_rank'] == 2
    assert [(entry['input'], entry['radical_degree'], entry['exact_row'])
            for entry in docs[CONTROLS]['entries']] == [
                (2452, 3, ['-165', '0']), (2452, 5, ['-330', '0']),
                (2452, 7, ['-165', '0']), (27031, 7, ['1320', '0'])]
    counts = {1: [24, 63, 63, 135, 351],
              3: [1197, 2447, 2447, 4791, 13602],
              5: [9560, 18681, 18681, 35808, 103949],
              7: [24770, 47835, 47835, 91077, 266226]}
    for degree, path in ((1, N1), (3, N3), (5, N5)):
        entries = [entry for entry in docs[path]['entries'] if 'sector' in entry]
        assert [entry['target_weight_columns_scanned_until_first_hit'] for entry in entries] == counts[degree]
        assert all(entry['first_nonzero_raw_weight_basis'] is None for entry in entries)
    for index, path in enumerate(N7):
        doc = docs[path]
        assert doc['all_scanned_target_weight_rows_zero']
        assert [entry['target_weight_columns_scanned_until_first_hit'] for entry in doc['entries']] == counts[7]
        assert all(entry['first_nonzero_raw_weight_basis'] is None for entry in doc['entries'])
        assert doc['entries'][0]['unit_input'] == (54817, 27031, 2452)[index]
    # h6's three-row certificate binds complete N1/N3/N5 zero scans on both
    # previously selected inputs 54817 and 27031. The new row2452 is above.
    h6_inputs = h6['input_sha256']
    assert any('h6-n5-indexed-row2.json' in name for name in h6_inputs)
    assert any('h6-n5-indexed-row4.json' in name for name in h6_inputs)
    assert any('grade18-h4-n3-first-row-shortcut.json' in name for name in h6_inputs)
    assert any('grade18-h4-n3-third-row-shortcut.json' in name for name in h6_inputs)
    first = geo['selected_independent_rows'][0]['values']
    second = geo['selected_independent_rows'][1]['values']
    assert [(row['input'], row['output']) for row in geo['selected_independent_rows']] == [(2452, 1641), (5737, 5739)]
    replay = docs[GEOROW]['rows']
    assert [(row['input'], row['output']) for row in replay] == [(2452, 1641), (5737, 5739),
                                                                (27031, 5739), (54817, 26898)]
    assert replay[0]['four_geometric_values'] == first
    assert replay[1]['four_geometric_values'] == second
    assert replay[2]['four_geometric_values'] == [2*value for value in second]
    assert replay[3]['four_geometric_values'] == [2*value for value in first]
    def extra(inp: int, out: int) -> int:
        return next(row['values'][1] for row in dual['rows'] if row['input'] == inp and row['output'] == out)
    rows = [first + [extra(2452, 1641)],
            [2*value for value in second] + [extra(27031, 5739)],
            [2*value for value in first] + [extra(54817, 26898)]]
    assert rows[1][-1] == 2*extra(5737, 5739)
    assert rows[2][-1] != 2*extra(2452, 1641)
    target_minor = [[row[i] for i in (0, 4, 1)] for row in rows]
    determinant = (target_minor[0][0]*(target_minor[1][1]*target_minor[2][2]-target_minor[1][2]*target_minor[2][1])
                   -target_minor[0][1]*(target_minor[1][0]*target_minor[2][2]-target_minor[1][2]*target_minor[2][0])
                   +target_minor[0][2]*(target_minor[1][0]*target_minor[2][1]-target_minor[1][1]*target_minor[2][0]))
    assert determinant == 716016199160429040107520000
    branches = {}
    for branch in ('plus', 'minus'):
        source_basis = h6['branches'][branch]['remaining_source_basis']
        assert len(source_basis) == 5
        restricted = [[sum(row[j]*source_basis[k][coordinate] for j, coordinate in enumerate((0, 2, 4, 6, 8)))
                       for k in range(5)] for row in rows]
        assert len(rref(restricted, 5)[0]) == 3
        kernel = nullspace(restricted, 5)
        assert len(kernel) == 2
        residual = [[sum(v[k]*source_basis[k][coordinate] for k in range(5))
                     for coordinate in range(20)] for v in kernel]
        branches[branch] = {'previous_dimension': 5, 'selected_h8_target_rank': 3,
                            'necessary_remaining_dimension': 2,
                            'residual_source_basis': residual}
    receipt = {'schema': 'p06-grade14-h8-three-row-necessary-reduction-v1',
               'passed': True, 'status': 'producer_pending_independent_audit',
               'common_parameter': "A'=w1 wedge (v2 wedge v3 wedge v4), i_p A'=B/2",
               'target_type': 'Spin9 highest 768, weight (3,3,3,1)',
               'selector_height': 8,
               'selected_rows': [{'input': inp, 'output': out, 'five_source_values': values}
                                 for (inp, out), values in zip(((2452, 1641), (27031, 5739), (54817, 26898)), rows)],
               'three_by_three_minor_on_q1_geometric_q1_extra_q3_geometric': determinant,
               'complete_h7_ambient_correction': 'N7+sN5+s²N3+s³N1',
               'raw_target_weight_columns_per_row': {str(degree): sum(counts[degree]) for degree in counts},
               'correction_rows_zero': True, 'branches': branches,
               'input_sha256': {str(path.relative_to(ROOT)): sha(path) for path in paths},
               'scope': 'Producer exact necessary reduction from five to two source dimensions for homogeneous grade14 strict regular-G4, on three common-A-prime selected rows. Complete ambient h7 correction rows are zero, but independent N7 rows6/7 and new lower-correction row2452 replay are pending. Other selector rows, h10+, mixed grade, poles, image-only descent and off-shell existence are open.'}
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
