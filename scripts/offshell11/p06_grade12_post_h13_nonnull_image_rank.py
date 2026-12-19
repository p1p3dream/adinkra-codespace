#!/usr/bin/env python3
"""Exact normalized-nonnull Fhat image rank on the post-h13 source residual."""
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
    'full29-stream-independent-audit',
    'h3-six-source-dual-target-preflight',
    'h5-seven-source-dual-target-preflight',
    'h7-twelve-source-dual-target-preflight',
    'h9-fourteen-source-dual-target-preflight',
    'h11-twelve-source-dual-target-preflight',
    'h11-additional-source-dual-target-preflight',
    'h13-thirteen-source-dual-target-preflight',
    'h13-additional-source-dual-target-preflight',
    'h13-third-row-independent-audit',
)
PATHS = {name: P06 / f'{STEM}{name}.json' for name in NAMES}
OUT = P06 / f'{STEM}post-h13-normalized-nonnull-image-rank.json'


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
    d = {name: json.loads(path.read_text()) for name, path in PATHS.items()}
    assert all(x['passed'] for x in d.values())
    assert d['h13-third-row-independent-audit']['necessary_remaining_dimension'] == 5
    full = d['full29-stream-rank']
    names = full['ordered_columns']
    h3 = d['h3-six-source-dual-target-preflight']['rows']
    h5 = d['h5-seven-source-dual-target-preflight']['rows']
    h7 = d['h7-twelve-source-dual-target-preflight']['rows']
    h9 = d['h9-fourteen-source-dual-target-preflight']['rows']
    h11 = d['h11-twelve-source-dual-target-preflight']['rows']
    h11_more = d['h11-additional-source-dual-target-preflight']['rows']
    h13 = d['h13-thirteen-source-dual-target-preflight']['rows']
    h13_more = d['h13-additional-source-dual-target-preflight']['rows']
    branches = {}
    for branch in ('plus', 'minus'):
        data = full['branches'][branch]
        assert data['constrained_longitudinal120_image_rank'] == 4
        c_basis = data['C_integer_kernel_basis']
        assert len(c_basis) == 26
        witness = [e['row'] for e in data['image_witnesses']]
        assert len(witness) == 4
        full_projection = [[sum(a * b for a, b in zip(row, vector))
                            for vector in c_basis] for row in witness]
        assert 26 - len(nullspace(full_projection, 26)) == 4
        equations = [e['row'] for e in data['C_witnesses']]
        for i in (26, 27, 28):
            unit = [0] * 29
            unit[i] = 1
            equations.append(unit)
        equations.extend(source_row(e, names) for e in
                         h3[:4] + h5[:3] + h7[:2] + h9[:2] +
                         [h11[1], h11_more[0], h11_more[2], h11_more[3],
                          h13[2], h13_more[0], h13_more[1]])
        residual = nullspace(equations, 29)
        assert len(residual) == 5
        projected = [[sum(a * b for a, b in zip(row, vector))
                      for vector in residual] for row in witness]
        rank = 5 - len(nullspace(projected, 5))
        assert rank == 3
        minor = determinant([[row[j] for j in (0, 1, 2)]
                             for row in projected[1:4]])
        assert minor != 0
        branches[branch] = {
            'post_h13_source_dimension': 5,
            'normalized_nonnull_image_rank': rank,
            'normalized_nonnull_image_kernel_dimension': 5 - rank,
            'witness_minor_rows': [1, 2, 3],
            'witness_minor_columns': [0, 1, 2],
            'witness_minor': str(minor),
            'projected_image_witness_rows': [[str(x) for x in row]
                                             for row in projected],
        }
    report = {
        'schema': 'p06-grade12-post-h13-normalized-nonnull-image-rank-v1',
        'passed': True,
        'branches': branches,
        'input_sha256': {str(path.relative_to(ROOT)): sha(path)
                         for path in PATHS.values()},
        'scope': 'Exact Fhat image rank three on the post-h13 five-dimensional source span at normalized nonnull p=z and longitudinal120 input. This is not an h15 null-jet image quotient or a selector result; s-dependent boost/source dressings remain separate.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
