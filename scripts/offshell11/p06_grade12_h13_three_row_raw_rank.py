#!/usr/bin/env python3
"""Raw h13 target rank after four correction-clean h11 rows."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

from p06_grade18_geometric_stream_rank import nullspace

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / 'docs/11d-offshell-work/P06'
STEM = 'actual-image-curvature-fourform-grade12-'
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
    'h13-additional-source-dual-target-preflight',
    'h13-row2452-independent-audit',
    'h13-row46241-independent-audit',
    'h13-row6169-independent-audit',
)
PATHS = {name: P06 / f'{STEM}{name}.json' for name in NAMES}
OUT = P06 / f'{STEM}h13-three-row-raw-rank.json'


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def source_row(entry: dict, names: list[str]) -> list[int]:
    result = [0] * len(names)
    for name, value in entry['source_values'].items():
        result[names.index(name)] = int(value)
    return result


def determinant(a: list[list[int]]) -> int:
    return (a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1])
            - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
            + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0]))


def main() -> None:
    data = {name: json.loads(path.read_text()) for name, path in PATHS.items()}
    assert all(x['passed'] for x in data.values())
    assert data['h11-fourth-row-independent-audit']['necessary_remaining_dimension'] == 8
    assert data['h13-row2452-independent-audit']['primary_sha256'] == sha(PATHS['h13-thirteen-source-dual-target-preflight'])
    assert all(data[name]['primary_sha256'] == sha(PATHS['h13-additional-source-dual-target-preflight'])
               for name in ('h13-row46241-independent-audit',
                            'h13-row6169-independent-audit'))
    full = data['full29-stream-rank']
    names = full['ordered_columns']
    h3 = data['h3-six-source-dual-target-preflight']['rows']
    h5 = data['h5-seven-source-dual-target-preflight']['rows']
    h7 = data['h7-twelve-source-dual-target-preflight']['rows']
    h9 = data['h9-fourteen-source-dual-target-preflight']['rows']
    h11 = data['h11-twelve-source-dual-target-preflight']['rows']
    extra = data['h11-additional-source-dual-target-preflight']['rows']
    h13 = data['h13-thirteen-source-dual-target-preflight']['rows']
    more = data['h13-additional-source-dual-target-preflight']['rows']
    target = [h13[2], *more]
    assert [(e['input'], e['output']) for e in target] == [
        (2452, 1641), (46241, 45673), (6169, 5739)]
    branches = {}
    for branch in ('plus', 'minus'):
        equations = [e['row'] for e in full['branches'][branch]['C_witnesses']]
        for i in (26, 27, 28):
            unit = [0] * 29
            unit[i] = 1
            equations.append(unit)
        equations.extend(source_row(e, names) for e in
                         h3[:4] + h5[:3] + h7[:2] + h9[:2] +
                         [h11[1], extra[0], extra[2], extra[3]])
        basis = nullspace(equations, 29)
        assert len(basis) == 8
        projected = [[sum(x * y for x, y in zip(source_row(e, names), vector))
                      for vector in basis] for e in target]
        assert 8 - len(nullspace(projected, 8)) == 3
        minor = determinant([[row[j] for j in (3, 5, 6)] for row in projected])
        assert minor == 34689634798594955685608864494506284679168000000000
        branches[branch] = {
            'post_h11_source_dimension': 8,
            'raw_h13_three_row_target_rank': 3,
            'three_by_three_minor_columns': [3, 5, 6],
            'three_by_three_minor': str(minor),
            'projected_rows': [[str(x) for x in row] for row in projected],
        }
    report = {
        'schema': 'p06-grade12-h13-three-row-raw-rank-v1',
        'passed': True,
        'valid_selector_inference': False,
        'selected_rows': [[e['input'], e['output']] for e in target],
        'branches': branches,
        'input_sha256': {str(path.relative_to(ROOT)): sha(path) for path in PATHS.values()},
        'scope': 'Target-only rank three on the exact post-h11 eight-dimensional source residual in both branches. Ambient h12 correction rows remain open; no selector reduction is claimed.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
