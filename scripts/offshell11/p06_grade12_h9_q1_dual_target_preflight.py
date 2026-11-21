#!/usr/bin/env python3
"""Selected grade12 h9 q1 target rows without expanding huge primal split jets."""
from __future__ import annotations

import hashlib
import json
import subprocess
from collections import defaultdict
from pathlib import Path

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q
from p06_grade14_h8_q1_dual_target_probe import allowed_masks, read, write

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / 'docs/11d-offshell-work/P06'
SOURCES = P06 / 'actual-image-curvature-fourform-grade12-h9-first-formal-sources.json'
FORWARD = P06 / 'actual-image-curvature-fourform-grade12-h7-forward-dual-options.bin'
INVERSE = P06 / 'actual-image-curvature-fourform-grade12-h7-inverse-dual-options.bin'
EXE = ROOT / 'results/p06_grade12_filtered_rotor_d18'
OUT = P06 / 'actual-image-curvature-fourform-grade12-h9-q1-dual-target-preflight.json'
ROWS = ((54817, 26898), (27031, 5739))


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    sources = json.loads(SOURCES.read_text())
    assert sources['passed']
    entries = [e for e in sources['entries'] if e['momentum_degree'] == 1]
    assert len(entries) == 2 and all(e['formal_degree'] == 18 for e in entries)
    formal = [(e['name'], read(ROOT / e['formal_payload'], b'P06F14I1')) for e in entries]
    states, starts, sizes, offsets, matrix = fock.load_pbw()
    wanted = {out for _, out in ROWS}
    reverse = {out: [] for out in wanted}
    for index, state in enumerate(states):
        for j in range(sizes[index]):
            outindex = starts[index] + j
            out = states[outindex]
            if out not in wanted:
                continue
            raw = matrix[offsets[index] + j]
            assert raw % 256 == 0
            factor = raw // 256 + (660 if outindex == index else 0)
            if factor:
                reverse[out].append((state, factor))
    for row in reverse.values():
        row.sort()
    results = []
    for inp, out in ROWS:
        unit_functional = defaultdict(int)
        for state, rf in right_q.right_charge_input(inp).items():
            for intermediate, ff in reverse[out]:
                for mask in allowed_masks(state, intermediate, 18):
                    coefficient = fock.source_action(state, fock.terms([(mask, 1)])).get(intermediate, 0)
                    if coefficient:
                        unit_functional[mask] += rf * ff * coefficient
        unit_functional = {m: v for m, v in unit_functional.items() if v}
        source_path = P06 / f'actual-image-curvature-fourform-grade12-h9-q1-dual-{inp}-input.bin'
        first_path = P06 / f'actual-image-curvature-fourform-grade12-h9-q1-dual-{inp}-n9.bin'
        second_input = P06 / f'actual-image-curvature-fourform-grade12-h9-q1-dual-{inp}-second-input.bin'
        second_path = P06 / f'actual-image-curvature-fourform-grade12-h9-q1-dual-{inp}-formal.bin'
        write(source_path, b'P06F14I1', unit_functional)
        first_run = subprocess.run([str(EXE), str(source_path), str(FORWARD),
                                    str(first_path), '9'], check=True, capture_output=True, text=True)
        first = read(first_path, b'P06F14O1')
        write(second_input, b'P06F14I1', first)
        second_run = subprocess.run([str(EXE), str(second_input), str(INVERSE),
                                     str(second_path), '-1'], check=True, capture_output=True, text=True)
        dual = read(second_path, b'P06F14O1')
        values = {}
        for name, source in formal:
            numerator = sum(value * dual.get(mask, 0) for mask, value in source.items())
            assert numerator % 1024 == 0
            values[name] = numerator // 1024
        results.append({'input': inp, 'output': out,
                        'right_charge_support': len(right_q.right_charge_input(inp)),
                        'fhat_reverse_row': [list(x) for x in reverse[out]],
                        'unit_functional_support': len(unit_functional),
                        'first_dual_support': len(first), 'formal_dual_support': len(dual),
                        'first_run': first_run.stdout.strip(),
                        'second_run': second_run.stdout.strip(),
                        'source_values': values})
        print(inp, out, values, first_run.stdout.strip(), second_run.stdout.strip(), flush=True)
    paths = [SOURCES, FORWARD, INVERSE, EXE, fock.PBW,
             *(ROOT / e['formal_payload'] for e in entries)]
    report = {'schema': 'p06-grade12-h9-q1-dual-target-preflight-v1', 'passed': True,
              'rows': results,
              'input_sha256': {str(path.relative_to(ROOT)): sha(path) for path in paths},
              'method': 'Graded right-Q then archived PBW reverse left-Fhat. First transpose-forward rotor projected to N9, then inverse-transpose rotor to the normalized formal source. Divide by 2 for A\' and 2^9 for the unit rotor.',
              'scope': 'Two raw h9 q1 target rows only. Five other first-h9 channels, later jets, constrained-source residual projection and complete h8 correction remain open.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
