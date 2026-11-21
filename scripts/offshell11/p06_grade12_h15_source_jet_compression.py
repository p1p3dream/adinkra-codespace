#!/usr/bin/env python3
"""Exact post-h13 grade12 h15 source-jet projection, without selector inference."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

from p06_grade12_post_h13_nonnull_image_rank import (
    ROOT, P06, PATHS, nullspace, source_row,
)
from p06_grade14_h8_q1_dual_target_probe import read

MANIFEST = P06 / 'actual-image-curvature-fourform-grade12-h15-eleven-formal-source-manifest.json'
OUT = P06 / 'actual-image-curvature-fourform-grade12-h15-source-jet-compression.json'
MASK = 66911616


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def residual_basis(data: dict, branch: str) -> tuple[list[str], list[list[int]]]:
    full = data['full29-stream-rank']
    names = full['ordered_columns']
    equations = [entry['row'] for entry in full['branches'][branch]['C_witnesses']]
    for index in (26, 27, 28):
        unit = [0] * 29
        unit[index] = 1
        equations.append(unit)
    h3 = data['h3-six-source-dual-target-preflight']['rows']
    h5 = data['h5-seven-source-dual-target-preflight']['rows']
    h7 = data['h7-twelve-source-dual-target-preflight']['rows']
    h9 = data['h9-fourteen-source-dual-target-preflight']['rows']
    h11 = data['h11-twelve-source-dual-target-preflight']['rows']
    h11_more = data['h11-additional-source-dual-target-preflight']['rows']
    h13 = data['h13-thirteen-source-dual-target-preflight']['rows']
    h13_more = data['h13-additional-source-dual-target-preflight']['rows']
    selected = (h3[:4] + h5[:3] + h7[:2] + h9[:2] +
                [h11[1], h11_more[0], h11_more[2], h11_more[3],
                 h13[2], h13_more[0], h13_more[1]])
    equations.extend(source_row(entry, names) for entry in selected)
    basis = nullspace(equations, 29)
    assert len(basis) == 5
    assert all(all(sum(a * b for a, b in zip(row, vector)) == 0
                   for row in equations) for vector in basis)
    return names, basis


def main() -> None:
    data = {name: json.loads(path.read_text()) for name, path in PATHS.items()}
    assert all(value['passed'] for value in data.values())
    assert data['h13-third-row-independent-audit']['necessary_remaining_dimension'] == 5
    manifest = json.loads(MANIFEST.read_text())
    assert manifest['passed'] and len(manifest['entries']) == 11
    entries = manifest['entries']
    for entry in entries:
        path = ROOT / entry['formal_payload']
        assert sha(path) == entry['formal_payload_sha256']
    names_to_entries = {entry['name']: entry for entry in entries}
    active = ('q2-theta16-00010', 'q4-theta20-00010',
              'q6-theta24-00010', 'q2-theta16-00010-extra',
              'q2-theta16-10100')
    branches = {}
    for branch in ('plus', 'minus'):
        column_names, basis = residual_basis(data, branch)
        projection = [[int(vector[column_names.index(entry['name'])])
                       for vector in basis] for entry in entries]
        kernel = nullspace(projection, 5)
        assert len(kernel) == 3
        zero_channels = [entry['name'] for entry, row in zip(entries, projection)
                         if not any(row)]
        assert len(zero_channels) == 6
        assert set(zero_channels) == {entry['name'] for entry in entries} - set(active)
        q4_row = projection[[entry['name'] for entry in entries].index('q4-theta20-00010')]
        extra_row = projection[[entry['name'] for entry in entries].index('q2-theta16-00010-extra')]
        minor = q4_row[0] * extra_row[2] - q4_row[2] * extra_row[0]
        assert minor != 0
        assert all(all(sum(row[j] * vector[j] for j in range(5)) == 0
                       for row in projection) for vector in kernel)
        branches[branch] = {
            'post_h13_source_dimension': 5,
            'candidate_channel_coordinate_rank': 2,
            'candidate_channel_coordinate_kernel_dimension': 3,
            'eleven_by_five_source_coordinate_matrix': [[str(x) for x in row]
                                                       for row in projection],
            'kernel_in_post_h13_integer_basis': [[str(x) for x in row] for row in kernel],
            'zero_source_channels': zero_channels,
            'rank_two_minor_rows': ['q4-theta20-00010', 'q2-theta16-00010-extra'],
            'rank_two_minor_columns': [0, 2],
            'rank_two_minor': str(minor),
        }
    q2_geom = read(ROOT / names_to_entries['q2-theta16-00010']['formal_payload'], b'P06F14I1')
    q2_extra = read(ROOT / names_to_entries['q2-theta16-00010-extra']['formal_payload'], b'P06F14I1')
    q2_10100 = read(ROOT / names_to_entries['q2-theta16-10100']['formal_payload'], b'P06F14I1')
    q4_geom = read(ROOT / names_to_entries['q4-theta20-00010']['formal_payload'], b'P06F14I1')
    assert MASK not in q2_geom
    source_witnesses = {}
    for branch, item in branches.items():
        matrix = item['eleven_by_five_source_coordinate_matrix']
        e_index = [entry['name'] for entry in entries].index('q2-theta16-00010-extra')
        s_index = [entry['name'] for entry in entries].index('q2-theta16-10100')
        coefficient = (int(matrix[e_index][2]) * q2_extra.get(MASK, 0)
                       + int(matrix[s_index][2]) * q2_10100.get(MASK, 0))
        assert coefficient != 0
        source_witnesses[branch] = str(coefficient)
    report = {
        'schema': 'p06-grade12-h15-source-jet-compression-v1',
        'passed': False,
        'valid_formal_jet_rank_inference': False,
        'source_names': [entry['name'] for entry in entries],
        'branches': branches,
        'formal_source_witnesses': {
            'q4_geometric_formal_degree': 12,
            'q4_geometric_support': len(q4_geom),
            'q2_extra_mask_outside_q2_geometric': MASK,
            'q2_extra_mask_coefficients': {
                'extra': q2_extra.get(MASK, 0),
                'theta16_10100': q2_10100.get(MASK, 0),
            },
            'projected_q2_extra_mask_coefficient': source_witnesses,
        },
        'input_sha256': {
            **{str(path.relative_to(ROOT)): sha(path) for path in PATHS.values()},
            str(MANIFEST.relative_to(ROOT)): sha(MANIFEST),
        },
        'scope': 'RETRACTED as an actual h15 source-jet rank. This is only the rank-two candidate channel-coordinate matrix before exterior rotor projection to N11/N9/N7. That projection may annihilate these channels. No target, correction or selector inference.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
