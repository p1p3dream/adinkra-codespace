#!/usr/bin/env python3
"""Scoped grade12 h7 selected-row rank after the sealed h1/h3/h5 gates."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

from p06_grade18_geometric_stream_rank import nullspace

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / 'docs/11d-offshell-work/P06'
FULL = P06 / 'actual-image-curvature-fourform-grade12-full29-stream-rank.json'
H1 = P06 / 'actual-image-curvature-fourform-grade12-q5-h1-independent-audit.json'
H3 = P06 / 'actual-image-curvature-fourform-grade12-h3-necessary-independent-audit.json'
H3_TARGET = P06 / 'actual-image-curvature-fourform-grade12-h3-six-source-dual-target-preflight.json'
H5 = P06 / 'actual-image-curvature-fourform-grade12-h5-necessary-independent-audit.json'
H5_TARGET = P06 / 'actual-image-curvature-fourform-grade12-h5-seven-source-dual-target-preflight.json'
BRIDGE = P06 / 'actual-image-curvature-fourform-grade12-h7-geometric-scale-bridge.json'
MANIFEST = P06 / 'actual-image-curvature-fourform-grade12-h7-twelve-source-manifest.json'
TARGET = P06 / 'actual-image-curvature-fourform-grade12-h7-twelve-source-dual-target-preflight.json'
CORRECTION = P06 / 'actual-image-curvature-fourform-grade16-h7-complete-independent-audit.json'
N6 = P06 / 'actual-image-curvature-fourform-grade16-h7-n6-full-independent-audit.json'
OUT = P06 / 'actual-image-curvature-fourform-grade12-h7-two-row-necessary-reduction.json'


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def full_row(entry: dict, names: list[str]) -> list[int]:
    row = [0] * len(names)
    for name, value in entry['source_values'].items():
        row[names.index(name)] = value
    return row


def main() -> None:
    paths = [FULL, H1, H3, H3_TARGET, H5, H5_TARGET, BRIDGE, MANIFEST,
             TARGET, CORRECTION, N6]
    full, h1, h3, h3_target, h5, h5_target, bridge, manifest, target, correction, n6 = [
        json.loads(path.read_text()) for path in paths]
    assert all(item['passed'] for item in (full, h1, h3, h3_target, h5, h5_target,
                                          bridge, manifest, target, correction, n6))
    assert len(full['ordered_columns']) == 29 and len(manifest['entries']) == 12
    assert [entry['name'] for entry in manifest['entries']] == target['source_names']
    assert bridge['all_cell_entries'] == [
        {'name': f'q{q}-theta{theta}-00010', 'power': power,
         'source_scale': -(1 << power), 'all_cell_support': count,
         'all_cell_equal': True}
        for q, theta, power, count in ((2, 16, 7, 3432), (4, 20, 5, 2002),
                                       (6, 24, 3, 364), (8, 28, 1, 14))]
    selected = ((54817, 26898), (27031, 5739))
    assert [(row['input'], row['output']) for row in target['rows']] == list(selected)
    assert [row['unit_input_output'] for row in n6['rows']] == [list(pair) for pair in selected]
    assert n6['complete_raw_weight_columns_zero_per_row'] == 335372
    assert correction['complete_ambient_N6_raw_weight_row_zero_both']
    names = full['ordered_columns']
    h7_rows = [full_row(row, names) for row in target['rows']]
    branch_results = {}
    for branch in ('plus', 'minus'):
        equations = [entry['row'] for entry in full['branches'][branch]['C_witnesses']]
        for i in (26, 27, 28):
            row = [0] * 29
            row[i] = 1
            equations.append(row)
        equations.extend(full_row(row, names) for row in h3_target['rows'][:4])
        equations.extend(full_row(row, names) for row in h5_target['rows'][:3])
        residual = nullspace(equations, 29)
        assert len(residual) == 16
        projected = [[sum(row[i] * vector[i] for i in range(29)) for vector in residual]
                     for row in h7_rows]
        determinant = projected[0][0] * projected[1][1] - projected[0][1] * projected[1][0]
        assert determinant == -26072311717586534400
        branch_results[branch] = {'post_h5_source_dimension': 16,
                                  'h7_two_row_rank': 2,
                                  'necessary_dimension_after_h7': 14,
                                  'minor_basis_indices': [0, 1],
                                  'minor_determinant': determinant,
                                  'selected_target_matrix': projected}
    report = {'schema': 'p06-grade12-h7-two-row-necessary-reduction-v1',
              'passed': True, 'independent_grade12_h7_target_replay_pending': True,
              'valid_full_grade12_selector_inference': False,
              'selected_rows': [list(pair) for pair in selected],
              'ambient_h6_correction': 'N6 plus s*N4 plus s²*N2 plus s³*N0. The same literal rows and Morita/Fhat operator were independently zero-certified at grade16; N6 has 335372 complete raw target-weight columns per row.',
              'branches': branch_results,
              'input_sha256': {str(path.relative_to(ROOT)): sha(path) for path in paths},
              'scope': 'Provisional selected-row necessary grade12 reduction 16→14 in the strict homogeneous regular-G4 common-A\' family. Full h7 target source provenance and independent row replay pending. Higher heights, mixed grades and poles excluded from this claim.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT), {key: value['minor_determinant'] for key, value in branch_results.items()})


if __name__ == '__main__':
    main()
