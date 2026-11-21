#!/usr/bin/env python3
"""Selected exact grade10 h2 raw targets via a dual exterior rotor."""
from __future__ import annotations

import hashlib
import json
import struct
import subprocess
from collections import defaultdict
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q
from p06_grade14_h8_q1_dual_target_probe import allowed_masks, read, write

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / 'docs/11d-offshell-work/P06'
JETS = P06 / 'actual-image-curvature-fourform-grade10-q5-h2-filtered-jets.json'
EXE = ROOT / 'results/p06_grade14_filtered_rotor_generic'
OUT = P06 / 'actual-image-curvature-fourform-grade10-q5-h2-dual-target-preflight.json'
ROWS = ((54817, 26898), (6169, 5739), (46241, 45673),
        (32389, 28566), (5864, 27070), (27031, 5739),
        (2452, 1641), (5737, 5739), (46241, 27058),
        (32389, 26886), (0, 32771), (0, 296), (0, 2))


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    jets = json.loads(JETS.read_text())
    assert jets['passed'] and len(jets['entries']) == 3
    sources = []
    for entry in jets['entries']:
        path = ROOT / entry['split_payload']
        assert sha(path) == entry['split_payload_sha256']
        sources.append((entry['name'], read(path, b'P06H10J1')))
    gamma_blob = fock.GAMMA.read_bytes()
    assert gamma_blob[:8] == b'SQPGATE1'
    gamma = np.frombuffer(gamma_blob, dtype='<i2', count=11*32*32,
                          offset=72).astype(np.int64).reshape(11, 32, 32)
    transpose = (np.eye(32, dtype=np.int64) + gamma[0] @ (gamma[1] + gamma[6])).T
    options = []
    for j in range(32):
        choices = [(i, int(transpose[i,j])) for i in range(32)
                   if transpose[i,j]]
        assert len(choices) == 2 and choices[0][0] < 16 <= choices[1][0]
        options.extend((*choices[0], *choices[1]))
    options_path = P06 / 'actual-image-curvature-fourform-grade10-q5-h2-dual-options.bin'
    options_path.write_bytes(struct.pack('<128i', *options))
    states, starts, sizes, offsets, matrix = fock.load_pbw()
    wanted = {out for _, out in ROWS}
    reverse = {out: [] for out in wanted}
    for index, state in enumerate(states):
        for j in range(sizes[index]):
            output_index = starts[index] + j
            output = states[output_index]
            if output not in wanted:
                continue
            raw = matrix[offsets[index] + j]
            assert raw % 256 == 0
            factor = raw // 256 + (660 if output_index == index else 0)
            if factor:
                reverse[output].append((state, factor))
    rows = []
    degree, radical, scale = 12, 2, 1 << 6
    for inp, out in ROWS:
        right = right_q.right_charge_input(inp)
        functional = defaultdict(int)
        for state, right_factor in right.items():
            for intermediate, fhat_factor in reverse[out]:
                for mask in allowed_masks(state, intermediate, degree):
                    coefficient = fock.source_action(
                        state, fock.terms([(mask,1)])).get(intermediate, 0)
                    if coefficient:
                        functional[mask] += right_factor * fhat_factor * coefficient
        functional = {mask: value for mask, value in functional.items() if value}
        input_path = P06 / f'actual-image-curvature-fourform-grade10-h2-dual-{inp}-{out}-input.bin'
        output_path = P06 / f'actual-image-curvature-fourform-grade10-h2-dual-{inp}-{out}-n2.bin'
        write(input_path, b'P06F14I1', functional)
        subprocess.run([str(EXE), str(input_path), str(options_path),
                        str(output_path), str(radical)], check=True,
                       capture_output=True)
        dual = read(output_path, b'P06F14O1')
        values = {}
        for name, source in sources:
            numerator = sum(source.get(mask,0) * coefficient
                            for mask, coefficient in dual.items())
            assert numerator % scale == 0, (name, inp, out, numerator)
            values[name] = numerator // scale
        rows.append({'input':inp, 'output':out,
                     'fhat_reverse_row': [list(x) for x in reverse[out]],
                     'right_charge_support': len(right),
                     'source_values': values})
        print(inp, out, values, flush=True)
    report = {
        'schema': 'p06-grade10-q5-h2-dual-target-preflight-v1',
        'passed': True,
        'source_names': [name for name, _ in sources],
        'rows': rows,
        'method': 'Exact graded right-Q and full left-Fhat reverse rows, unit monomial functional, transpose Spin rotor filtered at N2, source pairing divided by 64.',
        'input_sha256': {str(path.relative_to(ROOT)): sha(path)
                         for path in (JETS, EXE, fock.GAMMA, fock.PBW,
                                      options_path)},
        'scope': 'Selected raw h2 target rows for three primitive q5 theta20 source lines. Complete ambient h1 correction and grade10 constrained C kernel untested.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT), flush=True)


if __name__ == '__main__':
    main()
