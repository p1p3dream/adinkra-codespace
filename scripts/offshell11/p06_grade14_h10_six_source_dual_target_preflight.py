#!/usr/bin/env python3
"""Selected exact h10 targets through dual exterior filtering."""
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
JETS = P06 / 'actual-image-curvature-fourform-grade14-h10-six-source-filtered-jets.json'
EXE = ROOT / 'results/p06_grade14_filtered_rotor_generic'
OUT = P06 / 'actual-image-curvature-fourform-grade14-h10-six-source-dual-target-preflight.json'
ROWS = ((2452, 1641), (27031, 5739), (54817, 26898), (5737, 5739))


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    jets = json.loads(JETS.read_text())
    assert jets['passed'] and len(jets['entries']) == 6
    gb = fock.GAMMA.read_bytes()
    assert gb[:8] == b'SQPGATE1'
    gamma = np.frombuffer(gb, dtype='<i2', count=11*32*32, offset=72).astype(np.int64).reshape(11, 32, 32)
    transpose = (np.eye(32, dtype=np.int64) + gamma[0] @ (gamma[1] + gamma[6])).T
    options = []
    for j in range(32):
        choices = [(i, int(transpose[i, j])) for i in range(32) if transpose[i, j]]
        assert len(choices) == 2 and choices[0][0] < 16 <= choices[1][0]
        options.extend((*choices[0], *choices[1]))
    options_path = P06 / 'actual-image-curvature-fourform-grade14-h10-dual-options.bin'
    options_path.write_bytes(struct.pack('<128i', *options))
    groups = defaultdict(list)
    for entry in jets['entries']:
        path = ROOT / entry['payload']
        assert sha(path) == entry['payload_sha256']
        assert entry['stored_split_coefficient_denominator'] == 1
        group = (entry['formal_degree'], entry['radical_degree'])
        groups[group].append((entry['name'], read(path, b'P06H14J1')))
    pbw = fock.load_pbw()
    states, starts, sizes, offsets, matrix = pbw
    wanted = {out for _, out in ROWS}
    reverse = {out: [] for out in wanted}
    for index, state in enumerate(states):
        start, size = starts[index], sizes[index]
        for j in range(size):
            output_index = start + j
            output = states[output_index]
            if output not in wanted:
                continue
            assert matrix[offsets[index] + j] % 256 == 0
            factor = matrix[offsets[index] + j]//256 + (660 if output_index == index else 0)
            if factor:
                reverse[output].append((state, factor))
    for row in reverse.values():
        row.sort()
    output_rows = []
    for inp, out in ROWS:
        values = {}
        right = right_q.right_charge_input(inp)
        for (degree, radial), sources in groups.items():
            functional = defaultdict(int)
            for state, right_factor in right.items():
                for intermediate, fhat_factor in reverse[out]:
                    for mask in allowed_masks(state, intermediate, degree):
                        coefficient = fock.source_action(state, fock.terms([(mask, 1)])).get(intermediate, 0)
                        if coefficient:
                            functional[mask] += right_factor * fhat_factor * coefficient
            functional = {mask: value for mask, value in functional.items() if value}
            input_path = P06 / f'actual-image-curvature-fourform-grade14-h10-dual-{inp}-d{degree}-input.bin'
            output_path = P06 / f'actual-image-curvature-fourform-grade14-h10-dual-{inp}-d{degree}-n{radial}.bin'
            write(input_path, b'P06F14I1', functional)
            subprocess.run([str(EXE), str(input_path), str(options_path), str(output_path), str(radial)],
                           check=True, capture_output=True)
            dual = read(output_path, b'P06F14O1')
            scale = 1 << (degree//2)
            for name, source in sources:
                numerator = sum(source.get(mask, 0)*coefficient for mask, coefficient in dual.items())
                assert numerator % scale == 0, (name, inp, out, numerator, scale)
                values[name] = numerator//scale
        output_rows.append({'input': inp, 'output': out,
                            'fhat_reverse_row': [list(x) for x in reverse[out]],
                            'right_charge_support': len(right),
                            'source_values': values})
        print(inp, out, values, flush=True)
    receipt = {'schema': 'p06-grade14-h10-six-source-dual-target-preflight-v1',
               'passed': True, 'rows': output_rows,
               'source_names': [entry['name'] for entry in jets['entries']],
               'method': 'For each right-Q input and left-Fhat reverse row, enumerate connecting unit exterior masks at each source formal degree, apply the transpose rotor and radial-degree filter, then pair with exact split h10 source and divide by 2^(d/2).',
               'input_sha256': {str(path.relative_to(ROOT)): sha(path)
                                for path in (JETS, EXE, fock.GAMMA, fock.PBW, options_path)},
               'scope': 'Selected raw h10 target rows only, conditional on h8 selector reduction. Complete h9 ambient correction and h10 target rank remain open.'}
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
