#!/usr/bin/env python3
"""Direct forward check for four small h10 sources against dual target rows."""
from __future__ import annotations

import hashlib
import json
import struct
import subprocess
from pathlib import Path

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / 'docs/11d-offshell-work/P06'
JETS = P06 / 'actual-image-curvature-fourform-grade14-h10-six-source-filtered-jets.json'
DUAL = P06 / 'actual-image-curvature-fourform-grade14-h10-six-source-dual-target-preflight.json'
OPTIONS = P06 / 'actual-image-curvature-fourform-grade14-h6-forward-options.bin'
EXE = ROOT / 'results/p06_grade14_filtered_rotor_generic'
OUT = P06 / 'actual-image-curvature-fourform-grade14-h10-small-forward-dual-crosscheck.json'
NAMES = ('q2-theta18-00010', 'q4-theta22-00010', 'q6-theta26-00010', 'q8-theta30-00010')


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    jets = json.loads(JETS.read_text())
    dual = json.loads(DUAL.read_text())
    assert jets['passed'] and dual['passed']
    entries = {item['name']: item for item in jets['entries']}
    pbw = fock.load_pbw()
    inverse = {state: index for index, state in enumerate(pbw[0])}
    rows = [(item['input'], item['output']) for item in dual['rows']]
    summaries = []
    paths = [JETS, DUAL, OPTIONS, EXE, fock.PBW, fock.GAMMA]
    for name in NAMES:
        entry = entries[name]
        split = ROOT / entry['payload']
        blob = split.read_bytes()
        assert blob[:8] == b'P06H14J1'
        forward_input = P06 / f'actual-image-curvature-fourform-grade14-{name}-h10-forward-input.bin'
        forward_output = P06 / f'actual-image-curvature-fourform-grade14-{name}-h10-forward-numerator.bin'
        forward_input.write_bytes(b'P06F14I1' + blob[8:])
        run = subprocess.run([str(EXE), str(forward_input), str(OPTIONS), str(forward_output), '-1'],
                             check=True, capture_output=True, text=True)
        paths.extend((split, forward_input, forward_output))
        unit = forward_output.read_bytes()
        assert unit[:8] == b'P06F14O1'
        count = struct.unpack_from('<I', unit, 8)[0]
        assert len(unit) == 12 + 12*count
        scale = 1 << (entry['formal_degree']//2)
        records = []
        for index in range(count):
            mask, value = struct.unpack_from('<Iq', unit, 12 + 12*index)
            assert value % scale == 0
            records.append((mask, value//scale))
        prepared = fock.terms(records)
        observed = []
        for inp, out in rows:
            after = {}
            for state, factor in right_q.right_charge_input(inp).items():
                for target, value in fock.source_action(state, prepared).items():
                    after[target] = after.get(target, 0) + factor*value
            image, _ = right_q.left_f_after_t({target: value for target, value in after.items() if value}, pbw, inverse)
            actual = image.get(out, 0)
            expected = next(item['source_values'][name] for item in dual['rows']
                            if item['input'] == inp and item['output'] == out)
            assert actual == expected, (name, inp, out, actual, expected)
            observed.append({'input': inp, 'output': out, 'value': actual})
        summaries.append({'name': name, 'split_terms': entry['split_h10_terms'],
                          'unit_terms': count, 'scale': scale, 'forward_run': run.stdout.strip(),
                          'selected_rows': observed,
                          'forward_numerator_sha256': sha(forward_output)})
        print(name, count, flush=True)
    receipt = {'schema': 'p06-grade14-h10-small-forward-dual-crosscheck-v1',
               'passed': True, 'entries': summaries,
               'input_sha256': {str(path.relative_to(ROOT)): sha(path) for path in paths},
               'scope': 'Direct full exterior-forward checks on four small h10 sources and saved selected rows. Two large q2 sources, full target rank and h9 correction remain separate.'}
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
