#!/usr/bin/env python3
"""Propagate the exact h15 source-jet kernel to the next h17 source jet."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

from p06_grade12_h15_source_jet_compression import (
    ROOT, P06, PATHS, residual_basis,
)
from p06_grade12_post_h13_nonnull_image_rank import nullspace
from p06_grade14_h8_q1_dual_target_probe import read

H15 = P06 / 'actual-image-curvature-fourform-grade12-h15-source-jet-compression.json'
MANIFEST = P06 / 'actual-image-curvature-fourform-grade12-h17-eleven-formal-source-manifest.json'
OUT = P06 / 'actual-image-curvature-fourform-grade12-h17-on-h15-kernel-source-jet.json'


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    data = {name: json.loads(path.read_text()) for name, path in PATHS.items()}
    h15 = json.loads(H15.read_text())
    manifest = json.loads(MANIFEST.read_text())
    assert not h15['passed'] and manifest['passed'] and len(manifest['entries']) == 11
    entries = manifest['entries']
    for entry in entries:
        path = ROOT / entry['formal_payload']
        assert sha(path) == entry['formal_payload_sha256']
    entry_names = [entry['name'] for entry in entries]
    pivots = ('q1-theta14-00100-extra', 'q3-theta18-00100-extra',
              'q3-theta18-20100-copy1')
    branches = {}
    for branch in ('plus', 'minus'):
        source_names, basis = residual_basis(data, branch)
        h15_kernel = [[int(x) for x in vector] for vector in
                      h15['branches'][branch]['kernel_in_post_h13_integer_basis']]
        assert len(h15_kernel) == 3
        matrix = [[sum(int(basis[j][source_names.index(entry['name'])]) *
                       h15_kernel[k][j] for j in range(5))
                   for k in range(3)] for entry in entries]
        assert len(nullspace(matrix, 3)) == 0
        selected = [matrix[entry_names.index(name)] for name in pivots]
        assert selected[0][1:] == [0, 0]
        assert selected[1][0] == selected[1][2] == 0
        assert selected[2][:2] == [0, 0]
        minor = selected[0][0] * selected[1][1] * selected[2][2]
        assert minor != 0
        branches[branch] = {
            'h15_source_jet_kernel_dimension': 3,
            'h17_candidate_channel_coordinate_rank_on_that_kernel': 3,
            'eleven_by_three_coordinate_matrix': [[str(x) for x in row]
                                                 for row in matrix],
            'rank_three_minor_rows': list(pivots),
            'rank_three_minor_columns': [0, 1, 2],
            'rank_three_minor': str(minor),
        }
    lookup = {entry['name']: entry for entry in entries}
    q1 = read(ROOT / lookup[pivots[0]]['formal_payload'], b'P06F14I1')
    q3_extra = read(ROOT / lookup[pivots[1]]['formal_payload'], b'P06F14I1')
    q3_copy = read(ROOT / lookup[pivots[2]]['formal_payload'], b'P06F14I1')
    q3_witness = next(mask for mask in sorted(set(q3_copy) - set(q3_extra))
                      if q3_copy[mask])
    assert q1 and q3_extra and q3_copy and q3_witness == 98236800
    report = {
        'schema': 'p06-grade12-h17-on-h15-kernel-source-jet-v1',
        'passed': False,
        'valid_formal_jet_rank_inference': False,
        'branches': branches,
        'formal_source_independence': {
            'q1_extra_formal_degree': 18,
            'q3_extra_and_copy1_formal_degree': 14,
            'q1_extra_support': len(q1),
            'q3_extra_support': len(q3_extra),
            'q3_copy1_support': len(q3_copy),
            'q3_copy1_mask_outside_q3_extra': q3_witness,
            'q3_copy1_mask_coefficient': q3_copy[q3_witness],
        },
        'input_sha256': {
            **{str(path.relative_to(ROOT)): sha(path) for path in PATHS.values()},
            str(H15.relative_to(ROOT)): sha(H15),
            str(MANIFEST.relative_to(ROOT)): sha(MANIFEST),
        },
        'scope': 'RETRACTED as an h17 source-jet rank. The three-plane was the kernel of a candidate h15 channel-coordinate matrix, not the actual h15 split-jet map. This is only a candidate h17 channel-coordinate rank before its own exterior rotor projection. No source identity, target, correction or selector inference.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
