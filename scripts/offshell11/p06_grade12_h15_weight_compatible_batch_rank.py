#!/usr/bin/env python3
"""Target-only sixty-row h15 screen on the conditional post-h13 five-plane."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import p06_grade24_h3_type768_highest_gate as spin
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
    'h13-thirteen-source-dual-target-preflight',
    'h13-additional-source-dual-target-preflight',
    'h13-third-row-independent-audit',
    'h15-eleven-formal-source-manifest',
    'h15-weight-compatible-batch-preflight',
)
PATHS = {name: P06 / f'{STEM}{name}.json' for name in NAMES}
OUT = P06 / f'{STEM}h15-sixty-weight-compatible-raw-rank.json'


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def source_row(entry: dict, names: list[str]) -> list[int]:
    result = [0] * len(names)
    for name, value in entry['source_values'].items():
        result[names.index(name)] = int(value)
    return result


def weight(state: int) -> tuple[int, ...]:
    return tuple(sum(spin.sw(i)[j] for i in range(16) if (state >> i) & 1)
                 for j in range(4))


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
    batch = d['h15-weight-compatible-batch-preflight']['rows']
    assert len(batch) == 60
    assert all(tuple(weight(e['output'])[i] - weight(e['input'])[i]
                     for i in range(4)) == (1, 1, 1, -1) for e in batch)
    branches = {}
    for branch in ('plus', 'minus'):
        equations = [e['row'] for e in full['branches'][branch]['C_witnesses']]
        for i in (26, 27, 28):
            unit = [0] * 29
            unit[i] = 1
            equations.append(unit)
        equations.extend(source_row(e, names) for e in
                         h3[:4] + h5[:3] + h7[:2] + h9[:2] +
                         [h11[1], h11_more[0], h11_more[2], h11_more[3],
                          h13[2], h13_more[0], h13_more[1]])
        basis = nullspace(equations, 29)
        assert len(basis) == 5
        projected = [[sum(x * y for x, y in zip(source_row(e, names), vector))
                      for vector in basis] for e in batch]
        assert all(row == [0] * 5 for row in projected)
        branches[branch] = {'post_h13_source_dimension': 5,
                            'sampled_target_rank': 0,
                            'all_sixty_projected_rows_zero': True}
    report = {
        'schema': 'p06-grade12-h15-sixty-weight-compatible-raw-rank-v1',
        'passed': True,
        'valid_global_h15_identity_inference': False,
        'sampled_rows': 60,
        'observed_unit_fock_weight_shift': [1, 1, 1, -1],
        'branches': branches,
        'input_sha256': {str(path.relative_to(ROOT)): sha(path) for path in PATHS.values()},
        'scope': 'Target-only deterministic sixty-row weight-compatible screen. Zero on these rows does not prove a global h15 image identity or a selector condition; no N14 correction scan is justified by zero target rows.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
