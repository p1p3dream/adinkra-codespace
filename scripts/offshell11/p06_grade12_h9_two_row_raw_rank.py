#!/usr/bin/env python3
"""Target-only grade12 h9 rank on the gated 14D source span."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

from p06_grade18_geometric_stream_rank import nullspace

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / 'docs/11d-offshell-work/P06'
NAMES = ('full29-stream-rank', 'h3-six-source-dual-target-preflight',
         'h5-seven-source-dual-target-preflight', 'h7-twelve-source-dual-target-preflight',
         'h7-necessary-independent-audit', 'h9-first-formal-sources',
         'h9-later-formal-sources', 'h9-fourteen-source-dual-target-preflight',
         'h9-q1-target-independent-audit', 'h9-fourteen-target-independent-audit',
         'h9-n8-weight-independent-audit')
PATHS = [P06 / f'actual-image-curvature-fourform-grade12-{name}.json' for name in NAMES]
OUT = P06 / 'actual-image-curvature-fourform-grade12-h9-two-row-raw-rank.json'


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    full, h3, h5, h7, audit, first, later, target, q1, target_audit, n8 = [
        json.loads(path.read_text()) for path in PATHS]
    assert all(x['passed'] for x in (full, h3, h5, h7, audit, first, later,
                                   target, q1, target_audit, n8))
    assert n8['total_raw_columns'] == 532214
    assert len(first['entries']) == len(later['entries']) == 7
    assert target['source_names'] == [e['name'] for e in first['entries'] + later['entries']]
    names = full['ordered_columns']

    def row(entry):
        values = [0] * 29
        for name, value in entry['source_values'].items():
            values[names.index(name)] = value
        return values

    results = {}
    target_rows = [row(e) for e in target['rows']]
    assert [(e['input'], e['output']) for e in target['rows']] == [(54817, 26898), (27031, 5739)]
    for branch in ('plus', 'minus'):
        equations = [e['row'] for e in full['branches'][branch]['C_witnesses']]
        for i in (26, 27, 28):
            basis = [0] * 29
            basis[i] = 1
            equations.append(basis)
        equations.extend(row(e) for e in h3['rows'][:4] + h5['rows'][:3] + h7['rows'][:2])
        residual = nullspace(equations, 29)
        assert len(residual) == 14
        projected = [[sum(r[i] * vector[i] for i in range(29)) for vector in residual]
                     for r in target_rows]
        determinant = projected[0][0] * projected[1][1] - projected[0][1] * projected[1][0]
        assert determinant == -1427426476148215775232000
        results[branch] = {'post_h7_source_dimension': 14,
                           'raw_h9_target_rank': 2,
                           'basis_indices': [0, 1],
                           'determinant': determinant,
                           'projected_rows': projected}
    report = {'schema': 'p06-grade12-h9-two-row-raw-rank-v1', 'passed': True,
              'valid_selector_inference': False,
              'selected_rows': [[54817, 26898], [27031, 5739]],
              'branches': results,
              'ambient_h8_correction_inventory': 'N8+sN6+s²N4+s³N2+s⁴N0; N8 full row scans remain open',
              'input_sha256': {str(path.relative_to(ROOT)): sha(path) for path in PATHS},
              'scope': 'Raw h9 target rank two on post-h7 14D source span. No selector reduction until full ambient h8 correction replay.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT), {k: v['determinant'] for k, v in results.items()})


if __name__ == '__main__':
    main()
