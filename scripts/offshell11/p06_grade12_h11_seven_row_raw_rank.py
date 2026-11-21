#!/usr/bin/env python3
"""Raw h11 target rank on the exact post-h9 grade12 source lattice."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

from p06_grade18_geometric_stream_rank import nullspace

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / 'docs/11d-offshell-work/P06'
NAMES = ('full29-stream-rank', 'h3-six-source-dual-target-preflight',
         'h5-seven-source-dual-target-preflight', 'h7-twelve-source-dual-target-preflight',
         'h9-fourteen-source-dual-target-preflight', 'h9-necessary-independent-audit',
         'h11-twelve-source-dual-target-preflight',
         'h11-additional-source-dual-target-preflight',
         'h11-twelve-target-independent-audit',
         'h11-additional-target-independent-audit')
PATHS = [P06 / f'actual-image-curvature-fourform-grade12-{name}.json' for name in NAMES]
OUT = P06 / 'actual-image-curvature-fourform-grade12-h11-seven-row-raw-rank.json'


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def determinant(matrix: list[list[int]]) -> int:
    n = len(matrix)
    a = [row[:] for row in matrix]
    sign, previous = 1, 1
    for k in range(n - 1):
        if not a[k][k]:
            j = next(j for j in range(k + 1, n) if a[j][k])
            a[k], a[j] = a[j], a[k]
            sign = -sign
        pivot = a[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                numerator = a[i][j] * pivot - a[i][k] * a[k][j]
                assert numerator % previous == 0
                a[i][j] = numerator // previous
            a[i][k] = 0
        previous = pivot
    return sign * a[-1][-1]


def main() -> None:
    full, h3, h5, h7, h9, h9_audit, h11, extra, h11_audit, extra_audit = [
        json.loads(path.read_text()) for path in PATHS]
    assert all(item['passed'] for item in
               (full, h3, h5, h7, h9, h9_audit, h11, extra, h11_audit, extra_audit))
    names = full['ordered_columns']

    def row(entry: dict) -> list[int]:
        values = [0] * 29
        for name, value in entry['source_values'].items():
            values[names.index(name)] = value
        return values

    target = h11['rows'] + extra['rows']
    assert [(e['input'], e['output']) for e in target] == [
        (54817, 26898), (27031, 5739), (2452, 1641), (5864, 27070),
        (46241, 45673), (6169, 5739), (5737, 5739)]
    branches = {}
    for branch in ('plus', 'minus'):
        equations = [e['row'] for e in full['branches'][branch]['C_witnesses']]
        for i in (26, 27, 28):
            basis = [0] * 29
            basis[i] = 1
            equations.append(basis)
        equations.extend(row(e) for e in h3['rows'][:4] + h5['rows'][:3]
                         + h7['rows'][:2] + h9['rows'][:2])
        residual = nullspace(equations, 29)
        assert len(residual) == 12
        projected = [[sum(r[i] * v[i] for i in range(29)) for v in residual]
                     for r in map(row, target)]
        rank = 12 - len(nullspace(projected, 12))
        assert rank == 4
        selected_rows = [1, 2, 4, 5]
        selected_columns = [0, 3, 10, 11]
        minor = determinant([[projected[i][j] for j in selected_columns]
                             for i in selected_rows])
        assert minor != 0
        branches[branch] = {'post_h9_source_dimension': 12,
                            'raw_h11_seven_row_target_rank': rank,
                            'four_row_witness_indices': selected_rows,
                            'four_column_witness_indices': selected_columns,
                            'four_by_four_determinant': str(minor),
                            'projected_rows': [[str(x) for x in r] for r in projected]}
    report = {'schema': 'p06-grade12-h11-seven-row-raw-rank-v1', 'passed': True,
              'valid_selector_inference': False,
              'selected_rows': [[e['input'], e['output']] for e in target],
              'branches': branches,
              'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in PATHS},
              'scope': 'Target-only rank four on the exact post-h9 12-dimensional source residual in each branch. Ambient h10 N10 and lower correction rows are not yet complete; no selector reduction is claimed.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT), {k: v['four_by_four_determinant'] for k, v in branches.items()})


if __name__ == '__main__':
    main()
