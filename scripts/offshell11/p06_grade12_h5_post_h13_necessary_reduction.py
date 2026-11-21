#!/usr/bin/env python3
"""Bind the complete ambient h4 correction test for the residual h5 row."""
from __future__ import annotations

import hashlib
import json
import struct
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

from p06_grade12_h15_source_jet_compression import ROOT, P06, PATHS, residual_basis


GLOBAL = P06 / 'actual-image-curvature-fourform-grade12-h5-post-h13-global-target-rank.json'
N4 = P06 / 'actual-image-curvature-fourform-grade12-h5-post-h13-n4-row4-preflight.json'
N2 = P06 / 'actual-image-curvature-fourform-grade12-h5-post-h13-n2-row4.json'
N0 = P06 / 'actual-image-curvature-fourform-grade12-h5-post-h13-n0-row4.json'
H5 = P06 / 'actual-image-curvature-fourform-grade12-h5-seven-source-manifest.json'
H13 = P06 / 'actual-image-curvature-fourform-grade12-h13-third-row-independent-audit.json'
F6 = P06 / 'actual-image-curvature-fourform-selector-charge6-fhat-projector-independent-audit.json'
OUT = P06 / 'actual-image-curvature-fourform-grade12-h5-post-h13-necessary-reduction.json'


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sparse(path: Path) -> dict[tuple[int, int], int]:
    payload = path.read_bytes()
    assert payload[:8] == b'P06H5TG1'
    count = struct.unpack_from('<I', payload, 8)[0]
    assert len(payload) == 12 + 12 * count
    return {(a, b): value for a, b, value in
            struct.iter_unpack('<HHq', payload[12:])}


def main() -> None:
    paths = [GLOBAL, N4, N2, N0, H5, H13, F6, *PATHS.values()]
    global_target, n4, n2, n0, h5, h13, f6 = (
        json.loads(path.read_text()) for path in paths[:7])
    assert all(report['passed'] for report in
               (global_target, n4, n2, n0, h5, h13, f6))
    assert global_target['branches']['plus'] == global_target['branches']['minus']
    assert n4['full_raw_target_weight_basis_zero']
    n4_rows = [row for row in n4['entries'] if 'sector' in row]
    n2_rows = [row for row in n2['entries'] if 'sector' in row]
    assert [row['target_weight_columns_scanned_until_first_hit'] for row in n4_rows] == [13286, 25932, 13286, 25932]
    assert [row['target_weight_columns_scanned_until_first_hit'] for row in n2_rows] == [836, 1733, 836, 1733]
    assert all(row['first_nonzero_raw_weight_basis'] is None for row in n4_rows + n2_rows)
    n4_control = n4['entries'][-1]['unrestricted_physical_tensor_positive_control']
    n2_control = n2['entries'][-1]['unrestricted_physical_tensor_positive_control']
    assert n4_control['exact_row'] == ['0', '-165/2']
    assert n2_control['exact_row'] == ['0', '165/2']
    assert [sector['Fhat_row'] for sector in n0['rows'][0]['sectors']] == [['0', '0'], ['0', '0']]
    assert n0['rows'][0]['unit_input_output'] == [4, 1641]
    assert f6['exact_rank_by_squarefree_polynomial_and_trace'] == 120

    h5_names = [entry['name'] for entry in h5['entries']]
    assert len(h5_names) == 7
    data = {name: json.loads(path.read_text()) for name, path in PATHS.items()}
    branches = {}
    for branch in ('plus', 'minus'):
        names, basis = residual_basis(data, branch)
        assert len(basis) == 5
        projection = [[vector[names.index(name)] for vector in basis]
                      for name in h5_names]
        nonzero = [(name, row) for name, row in zip(h5_names, projection)
                   if any(row)]
        assert nonzero == [
            ('q3-theta18-20100-copy1', [0, 0, 0, 0, 1049280]),
            ('q5-theta22-20100-copy1', [0, 0, 0, 0, -39173120]),
            ('q7-theta26-20100-copy1', [0, 0, 0, 0, 3525580800]),
        ]
        branches[branch] = {'post_h13_source_dimension': 5,
                            'h5_active_source_channels': [name for name, _ in nonzero],
                            'selected_h5_target_row_on_residual_basis':
                            ['0', '0', '0', '0', str(Fraction(-387193385779200, 4))],
                            'complete_ambient_h4_correction_row_zero': True,
                            'necessary_selector_source_dimension_after_h5': 4}
    assert branches['plus'] == branches['minus']

    images = {entry['name']: sparse(ROOT / entry['target_payload'])
              for entry in global_target['source_stats']}
    for entry in global_target['source_stats']:
        path = ROOT / entry['target_payload']
        assert sha(path) == entry['target_sha256']
        paths.append(path)
    combined = defaultdict(int)
    for name, multiplier in zip(
            ('q3-theta18-20100-copy1', 'q5-theta22-20100-copy1',
             'q7-theta26-20100-copy1'), (16395, -2448320, 881395200)):
        for cell, value in images[name].items():
            combined[cell] += multiplier * value
    combined = {cell: value for cell, value in combined.items() if value}
    assert len(combined) == 10484
    assert combined[(4, 1641)] == -387193385779200
    assert global_target['branches']['plus']['exact_nonzero_witness'] == {
        'input': 4, 'output': 1641, 'value': '-387193385779200'}
    result = {
        'schema': 'p06-grade12-h5-post-h13-necessary-reduction-v1',
        'passed': True,
        'branches': branches,
        'height5_target_cells_exhaustively_checked': len(combined),
        'h4_correction_inventory': [
            {'radical_degree': 4, 's_power': 0, 'raw_weight_columns': 78436},
            {'radical_degree': 2, 's_power': 1, 'raw_weight_columns': 5138},
            {'radical_degree': 0, 's_power': 2, 'highest_lines': 2}],
        'selected_row': [4, 1641],
        'selected_fhat_reverse_row': [[1641, 660], [2454, -660]],
        'input_sha256': {str(path.relative_to(ROOT)): sha(path)
                         for path in sorted(set(paths))},
        'scope': ('Necessary first-selector reduction from the post-h13 five-plane '
                  'to a four-plane in the strict homogeneous grade12 regular-G4 '
                  'family on common physical84 A\u2032=w1\u2227B. The complete ambient h4 '
                  'Morita correction is zero on one nonzero h5 target row. '
                  'Higher target heights and full selector survival remain open. '
                  'No mixed grades, poles, changed parent, or off-shell claim.'),
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
