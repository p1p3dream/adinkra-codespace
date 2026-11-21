#!/usr/bin/env python3
"""Exact grade14 h10 two-row selector gate after h8 reduction."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / 'docs/11d-offshell-work/P06'
H8 = P06 / 'actual-image-curvature-fourform-grade14-h8-three-row-necessary-reduction.json'
PRE = P06 / 'actual-image-curvature-fourform-grade14-h10-conditional-preflight.json'
JETS = P06 / 'actual-image-curvature-fourform-grade14-h10-six-source-filtered-jets.json'
REGRESSION = P06 / 'actual-image-curvature-fourform-grade14-h10-source-regression.json'
TARGET = P06 / 'actual-image-curvature-fourform-grade14-h10-six-source-dual-target-preflight.json'
TARGET_RANK = P06 / 'actual-image-curvature-fourform-grade14-h10-conditional-target-rank2.json'
FORWARD = P06 / 'actual-image-curvature-fourform-grade14-h10-small-forward-dual-crosscheck.json'
W9 = P06 / 'actual-image-selector-n9-radial-wedge-audit.json'
CONTROLS = P06 / 'actual-image-selector-grade14-h10-n9-positive-controls.json'
N9 = [P06 / f'actual-image-selector-grade14-h10-n9-indexed-row{i}-early.json' for i in (7, 6)]
OUT = P06 / 'actual-image-curvature-fourform-grade14-h10-two-row-necessary-obstruction.json'


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    paths = [H8, PRE, JETS, REGRESSION, TARGET, TARGET_RANK, FORWARD, W9, CONTROLS, *N9]
    docs = {path: json.loads(path.read_text()) for path in paths}
    assert all(doc['passed'] for doc in docs.values())
    h8, pre, target_rank = (docs[path] for path in (H8, PRE, TARGET_RANK))
    assert h8['branches']['plus']['necessary_remaining_dimension'] == 2
    assert h8['branches']['minus']['necessary_remaining_dimension'] == 2
    assert pre['complete_regular_h9_correction'] == 'N9 + s*N7 + s²*N5 + s³*N3 + s⁴*N1'
    assert [entry['exact_row'] for entry in docs[CONTROLS]['entries']] == [['165', '0'], ['-1320', '0']]
    counts = [24770, 47835, 47835, 91077, 266226]
    for path, inp in zip(N9, (2452, 27031)):
        doc = docs[path]
        assert doc['all_scanned_target_weight_rows_zero']
        assert len(doc['entries']) == 5
        assert [entry['target_weight_columns_scanned_until_first_hit'] for entry in doc['entries']] == counts
        assert all(entry['unit_input'] == inp and entry['first_nonzero_raw_weight_basis'] is None
                   for entry in doc['entries'])
    branches = {}
    for branch in ('plus', 'minus'):
        result = target_rank['branches'][branch]
        assert result['selected_raw_target_rank_on_conditional_residual'] == 2
        assert result['selected_first_two_row_determinant'] != 0
        branches[branch] = {'after_h8_dimension': 2,
                            'h10_selected_two_row_determinant': result['selected_first_two_row_determinant'],
                            'necessary_remaining_dimension': 0}
    receipt = {'schema': 'p06-grade14-h10-two-row-necessary-obstruction-v1',
               'passed': True, 'status': 'producer_pending_independent_N9_audit',
               'common_parameter': "A'=w1 wedge (v2 wedge v3 wedge v4), i_p A'=B/2",
               'target_type': 'Spin9 highest 768, weight (3,3,3,1)',
               'selector_height': 10,
               'selected_rows': [[2452, 1641], [27031, 5739]],
               'complete_h9_ambient_correction': pre['complete_regular_h9_correction'],
               'N9_raw_target_weight_columns_per_row': sum(counts),
               'lower_h9_correction_reuse': 'The same two literal rows were complete correction-zero at h8 for N7/N5/N3/N1; multiplying by s preserves zero at h10. Only N9 is new.',
               'branches': branches,
               'input_sha256': {str(path.relative_to(ROOT)): sha(path) for path in paths},
               'scope': 'Producer exact necessary selector obstruction for the complete homogeneous grade14 strict regular-G4 constrained source family on the common physical84 highest input. Requires independent full N9 row replay before promotion. Excludes neither mixed grades, image-only descent, singular/pole lifts, changed parents nor off-shell existence.'}
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
