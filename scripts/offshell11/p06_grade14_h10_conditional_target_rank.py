#!/usr/bin/env python3
"""Exact selected raw h10 target rank on the conditional h8 residual."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

from p06_grade18_geometric_stream_rank import rref

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / 'docs/11d-offshell-work/P06'
PRE = P06 / 'actual-image-curvature-fourform-grade14-h10-conditional-preflight.json'
JETS = P06 / 'actual-image-curvature-fourform-grade14-h10-six-source-filtered-jets.json'
TARGET = P06 / 'actual-image-curvature-fourform-grade14-h10-six-source-dual-target-preflight.json'
OUT = P06 / 'actual-image-curvature-fourform-grade14-h10-conditional-target-rank2.json'


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    pre = json.loads(PRE.read_text())
    jets = json.loads(JETS.read_text())
    target = json.loads(TARGET.read_text())
    assert all(item['passed'] for item in (pre, jets, target))
    names = [item['name'] for item in pre['h10_source_blocks']]
    assert names == target['source_names'] == [item['name'] for item in jets['entries']]
    branches = {}
    for branch in ('plus', 'minus'):
        projection = pre['branches'][branch]['h10_six_source_coordinate_projection']
        assert len(projection) == 2 and all(len(row) == 6 for row in projection)
        rows = []
        for target_row in target['rows']:
            values = target_row['source_values']
            rows.append({'input': target_row['input'], 'output': target_row['output'],
                         'conditional_two_source_values': [sum(values[name]*vector[i]
                                                               for i, name in enumerate(names))
                                                           for vector in projection]})
        matrix = [row['conditional_two_source_values'] for row in rows]
        assert matrix[2] == [0, 0]
        assert matrix[3] == [matrix[1][0]//2, matrix[1][1]//2]
        assert len(rref(matrix, 2)[0]) == 2
        determinant = matrix[0][0]*matrix[1][1] - matrix[0][1]*matrix[1][0]
        assert determinant != 0
        branches[branch] = {'rows': rows, 'selected_first_two_row_determinant': determinant,
                            'selected_raw_target_rank_on_conditional_residual': 2}
    receipt = {'schema': 'p06-grade14-h10-conditional-target-rank2-v1', 'passed': True,
               'branches': branches,
               'input_sha256': {str(path.relative_to(ROOT)): sha(path)
                                for path in (PRE, JETS, TARGET)},
               'scope': 'Selected exact raw h10 target rank2 on a conditional two-dimensional source residual. The residual assumes completed h8 selector correction exclusion. No h9 ambient correction row has been screened, so no h10 selector or grade14 no-go follows.'}
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
