#!/usr/bin/env python3
"""Exact h7 charge-one target row on the post-h9 source three-plane."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import p06_grade24_h3_f1_probe as fock
from p06_grade14_h8_q1_dual_target_probe import read
from p06_grade12_h5_post_h13_global_target_rank import ROOT, P06, PATHS, residual_basis
from p06_grade12_h7_post_h9_full_output_countercanary import target_cell

CANARY = P06 / 'actual-image-curvature-fourform-grade12-h7-post-h9-full-output-countercanary.json'
Q2 = P06 / 'actual-image-curvature-fourform-grade12-h7-post-h5-q2-n7-pair-factorized-audit.json'
OUT = P06 / 'actual-image-curvature-fourform-grade12-h7-post-h9-full-output-three-source-row.json'
GEOM = ('q2-theta16-00010', 'q4-theta20-00010',
        'q6-theta24-00010', 'q8-theta28-00010')
Q2_COEFFS = {'q2-theta16-00010': -573510017,
             'q2-theta16-00010-extra': -8695908,
             'q2-theta16-10100': 1534572}
Q2_COMBO = 'q2-basis2-combined'


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    canary = json.loads(CANARY.read_text())
    q2 = json.loads(Q2.read_text())
    assert canary['passed'] and q2['passed']
    q = {32768: -1}
    left = {32771: 660}
    values = {}
    paths = [CANARY, Q2, fock.PBW, *PATHS.values()]
    for name in (Q2_COMBO, *GEOM):
        path = P06 / f'actual-image-curvature-fourform-grade12-h7-post-h5-{name}-unit.bin'
        source = read(path, b'P06F14O1')
        value, _, _ = target_cell(source, q, left)
        values[name] = value
        paths.append(path)
    assert [values[n] for n in (Q2_COMBO, *GEOM)] == [
        1424746161478041600, -3460300800, 162201600, -4055040, 42240]
    data = {name: json.loads(path.read_text()) for name, path in PATHS.items()}
    branches = {}
    for branch in ('plus', 'minus'):
        names, full = residual_basis(data, branch)
        multiple = 9 if branch == 'plus' else 1
        basis = [full[0], full[2],
                 [full[1][i] + multiple * full[3][i] for i in range(len(names))]]
        row = []
        decompositions = []
        for vector in basis:
            combo = vector[names.index('q2-theta16-00010-extra')] // Q2_COEFFS['q2-theta16-00010-extra']
            assert vector[names.index('q2-theta16-00010-extra')] == combo * Q2_COEFFS['q2-theta16-00010-extra']
            assert vector[names.index('q2-theta16-10100')] == combo * Q2_COEFFS['q2-theta16-10100']
            geometric_q2 = vector[names.index(GEOM[0])] - combo * Q2_COEFFS[GEOM[0]]
            value = combo * values[Q2_COMBO] + geometric_q2 * values[GEOM[0]]
            geometric = []
            for name, scale in zip(GEOM[1:], (4, 16, 64)):
                coefficient = vector[names.index(name)] * scale
                value += coefficient * values[name]
                geometric.append([name, coefficient])
            row.append(value)
            decompositions.append({'q2_combination_multiplier': combo,
                                   'remaining_geometric_q2_coefficient': geometric_q2,
                                   'other_scaled_geometric_coefficients': geometric})
        expected = ([83816391471267840, 5643009690729185280, 5252127601459200]
                    if branch == 'plus' else
                    [83816391471267840, 117372563672562401280, -15756382804377600])
        assert row == expected
        branches[branch] = {'source_dimension': 3,
                            'literal_input_output': [0, 32771],
                            'common_source_scale': 256,
                            'full_fhat_target_row': [str(x) for x in row],
                            'source_decompositions': decompositions}
    report = {'schema': 'p06-grade12-h7-post-h9-full-output-three-source-row-v1',
              'passed': True,
              'raw_channel_cells': {name: str(value) for name, value in values.items()},
              'branches': branches,
              'input_sha256': {str(path.relative_to(ROOT)): sha(path)
                               for path in sorted(set(paths))},
              'scope': ('Exact non-charge-six raw h7 target row on the full '
                        'post-h9 necessary source three-plane. Ambient h6 '
                        'correction remains open; no selector inference.')}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
