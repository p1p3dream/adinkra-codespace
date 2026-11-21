#!/usr/bin/env python3
"""Full-output h9 raw cell on the conditional two-row h7 survivor line."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import p06_grade24_h3_f1_probe as fock
from p06_grade14_h8_q1_dual_target_probe import read
from p06_grade12_h5_post_h13_global_target_rank import ROOT, P06, PATHS, residual_basis
from p06_grade12_h7_post_h9_full_output_countercanary import target_cell

H7_FIRST = P06 / 'actual-image-curvature-fourform-grade12-h7-full-output-necessary-independent-audit.json'
H7_SECOND = P06 / 'actual-image-curvature-fourform-grade12-h7-post-h9-full-output-second-three-source-row-independent-audit.json'
H9 = P06 / 'actual-image-curvature-fourform-grade12-h9-post-h5-global-target-rank.json'
OUT = P06 / 'actual-image-curvature-fourform-grade12-h9-conditional-h7-line-full-output-canary.json'
SOURCES = ('q1-theta14-00100', 'q1-theta14-00100-extra',
           'q3-theta18-00100', 'q3-theta18-00100-extra',
           'q5-theta22-00100', 'q7-theta26-00100', 'q9-theta30-00100')
SCALES = (1, 1, 4, 4, 16, 64, 256)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    assert all(json.loads(path.read_text())['passed'] for path in (H7_FIRST, H7_SECOND, H9))
    data = {name: json.loads(path.read_text()) for name, path in PATHS.items()}
    inputs = [H7_FIRST, H7_SECOND, H9, fock.PBW, *PATHS.values()]
    raw = {}
    support = {}
    for name in SOURCES:
        path = P06 / f'actual-image-curvature-fourform-grade12-h9-post-h5-{name}-unit.bin'
        unit = read(path, b'P06F14O1')
        value, middle_support, hits = target_cell(unit, {32768: -1}, {2: 660})
        raw[name] = value
        support[name] = {'unit_support': len(unit), 'middle_support_on_input0': middle_support,
                         'terms_reaching_selected_Fhat_row': len(hits),
                         'unit_payload_sha256': sha(path)}
        inputs.append(path)
    branches = {}
    for branch in ('plus', 'minus'):
        names, basis = residual_basis(data, branch)
        assert len(basis) == 5
        multiple = 9 if branch == 'plus' else 1
        v3 = [basis[1][i] + multiple * basis[3][i] for i in range(len(names))]
        a = -8470 if branch == 'plus' else 25410
        line = [a * basis[0][i] + 135169 * v3[i] for i in range(len(names))]
        coefficients = [line[names.index(name)] * scale
                        for name, scale in zip(SOURCES, SCALES)]
        value = sum(coefficient * raw[name]
                    for coefficient, name in zip(coefficients, SOURCES))
        expected = (2737574523798752644300800 if branch == 'plus' else
                    10988746490035816523366400)
        assert value == expected
        branches[branch] = {'line_in_post_h9_source_coordinates': [a, 0, 135169],
                            'source_coefficients_in_common_1024_scale':
                            {name: str(coefficient) for name, coefficient in zip(SOURCES, coefficients)},
                            'literal_input_output': [0, 2],
                            'output_absolute_charge': abs(fock.charge(2)),
                            'raw_target_cell_common_1024_scale': str(value)}
    assert abs(fock.charge(2)) == 1
    report = {'schema': 'p06-grade12-h9-conditional-h7-line-full-output-canary-v1',
              'passed': True,
              'right_q_action_on_literal_vacuum': [[32768, -1]],
              'complete_fhat_reverse_row_for_output2': [[2, 660]],
              'raw_channel_cells': {name: str(value) for name, value in raw.items()},
              'unit_source_support': support,
              'branches': branches,
              'input_sha256': {str(path.relative_to(ROOT)): sha(path)
                               for path in sorted(set(inputs))},
              'scope': ('Exact full-output raw h9 target cell on the one-dimensional '
                        'source line that would remain if both charge-one h7 rows '
                        'are correction-free. The second h7 correction audit and '
                        'ambient h8 correction on this h9 cell are open; no '
                        'selector reduction follows from this receipt.')}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
