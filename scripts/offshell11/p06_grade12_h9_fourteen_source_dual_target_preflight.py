#!/usr/bin/env python3
"""Two raw grade12 h9 rows on all first and next-jet source channels."""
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
FIRST = P06 / 'actual-image-curvature-fourform-grade12-h9-first-formal-sources.json'
LATER = P06 / 'actual-image-curvature-fourform-grade12-h9-later-formal-sources.json'
Q1 = P06 / 'actual-image-curvature-fourform-grade12-h9-q1-dual-target-preflight.json'
FORWARD = P06 / 'actual-image-curvature-fourform-grade12-h7-forward-dual-options.bin'
INVERSE = P06 / 'actual-image-curvature-fourform-grade12-h7-inverse-dual-options.bin'
EXE = ROOT / 'results/p06_grade12_filtered_rotor_d18'
OUT = P06 / 'actual-image-curvature-fourform-grade12-h9-fourteen-source-dual-target-preflight.json'
ROWS = ((54817, 26898), (27031, 5739))


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    first, later, q1 = [json.loads(path.read_text()) for path in (FIRST, LATER, Q1)]
    assert all(x['passed'] for x in (first, later, q1))
    entries = first['entries'] + later['entries']
    assert len(entries) == 14 and len(set(x['name'] for x in entries)) == 14
    groups = defaultdict(list)
    for entry in entries:
        path = ROOT / entry['formal_payload']
        assert sha(path) == entry['formal_payload_sha256']
        groups[(entry['formal_degree'], entry.get('first_radical_degree', entry.get('radical_degree')))].append(
            (entry['name'], read(path, b'P06F14I1')))
    assert set(groups) == {(18, 9), (14, 7), (10, 5), (6, 3), (2, 1)}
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
    output = []
    dual_paths = []
    for inp, out in ROWS:
        values = {}
        counts = {}
        for degree, radical in sorted(groups, reverse=True):
            if degree == 18:
                dual_path = P06 / f'actual-image-curvature-fourform-grade12-h9-q1-dual-{inp}-formal.bin'
                dual = read(dual_path, b'P06F14O1')
                q1_row = next(x for x in q1['rows'] if (x['input'], x['output']) == (inp, out))
                counts[f'd{degree}n{radical}'] = {'formal_dual_support': len(dual),
                                                 'reused_q1_receipt': sha(Q1)}
            else:
                functional = defaultdict(int)
                for state, rf in right_q.right_charge_input(inp).items():
                    for intermediate, ff in reverse[out]:
                        for mask in allowed_masks(state, intermediate, degree):
                            coefficient = fock.source_action(state, fock.terms([(mask, 1)])).get(intermediate, 0)
                            if coefficient:
                                functional[mask] += rf * ff * coefficient
                functional = {m: v for m, v in functional.items() if v}
                source_path = P06 / f'actual-image-curvature-fourform-grade12-h9-dual-{inp}-d{degree}-input.bin'
                first_path = P06 / f'actual-image-curvature-fourform-grade12-h9-dual-{inp}-d{degree}-n{radical}.bin'
                second_input = P06 / f'actual-image-curvature-fourform-grade12-h9-dual-{inp}-d{degree}-second-input.bin'
                dual_path = P06 / f'actual-image-curvature-fourform-grade12-h9-dual-{inp}-d{degree}-formal.bin'
                write(source_path, b'P06F14I1', functional)
                first_run = subprocess.run([str(EXE), str(source_path), str(FORWARD),
                                            str(first_path), str(radical)],
                                           check=True, capture_output=True, text=True)
                first_dual = read(first_path, b'P06F14O1')
                write(second_input, b'P06F14I1', first_dual)
                second_run = subprocess.run([str(EXE), str(second_input), str(INVERSE),
                                             str(dual_path), '-1'],
                                            check=True, capture_output=True, text=True)
                dual = read(dual_path, b'P06F14O1')
                counts[f'd{degree}n{radical}'] = {'unit_functional_support': len(functional),
                                                 'first_dual_support': len(first_dual),
                                                 'formal_dual_support': len(dual),
                                                 'first_run': first_run.stdout.strip(),
                                                 'second_run': second_run.stdout.strip()}
            dual_paths.append(dual_path)
            for name, source in groups[(degree, radical)]:
                numerator = sum(value * dual.get(mask, 0) for mask, value in source.items())
                scale = 2 * (1 << (degree // 2))
                assert numerator % scale == 0, (name, inp, out, numerator, scale)
                values[name] = numerator // scale
                if degree == 18:
                    assert values[name] == q1_row['source_values'][name]
        output.append({'input': inp, 'output': out, 'source_values': values,
                       'functional_counts': counts,
                       'fhat_reverse_row': [list(x) for x in reverse[out]]})
        print(inp, out, values, flush=True)
    paths = [FIRST, LATER, Q1, FORWARD, INVERSE, EXE, fock.PBW, *dual_paths,
             *(ROOT / entry['formal_payload'] for entry in entries)]
    report = {'schema': 'p06-grade12-h9-fourteen-source-dual-target-preflight-v1',
              'passed': True, 'source_names': [e['name'] for e in entries],
              'rows': output,
              'method': 'Right-Q then archived PBW reverse left-Fhat. For each formal degree, transpose-forward Spin rotor projected to N then inverse-transpose back to the normalized CUDA formal source, divided by 2*2^(d/2). Degree18 rows reuse the separately sealed q1 calculation.',
              'input_sha256': {str(path.relative_to(ROOT)): sha(path) for path in paths},
              'scope': 'Two raw h9 target rows on fourteen first/next-jet source channels. Post-h7 source projection, N8+sN6+s²N4+s³N2+s⁴N0 correction, and full selector remain open.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
