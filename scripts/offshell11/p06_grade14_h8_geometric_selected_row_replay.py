#!/usr/bin/env python3
"""Direct unit-Fock replay of the three geometric h8 selector rows."""
from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / 'docs/11d-offshell-work/P06'
GEO = P06 / 'actual-image-curvature-fourform-grade14-h8-four-geometric-global-rank.json'
OUT = P06 / 'actual-image-curvature-fourform-grade14-h8-geometric-selected-row-replay.json'
SOURCES = (('q1-theta16-00100', 256), ('q3-theta20-00100', 64),
           ('q5-theta24-00100', 16), ('q7-theta28-00100', 4))
ROWS = ((2452, 1641), (5737, 5739), (27031, 5739), (54817, 26898))


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    geo = json.loads(GEO.read_text())
    assert geo['passed'] and geo['global_raw_target_rank'] == 2
    pbw = fock.load_pbw()
    inverse = {state: index for index, state in enumerate(pbw[0])}
    values = {row: [] for row in ROWS}
    paths = [GEO, fock.PBW, fock.GAMMA]
    for name, scale in SOURCES:
        path = P06 / f'actual-image-curvature-fourform-grade14-{name}-h8-forward-numerator.bin'
        paths.append(path)
        blob = path.read_bytes()
        assert blob[:8] == b'P06F14O1'
        count = struct.unpack_from('<I', blob, 8)[0]
        assert len(blob) == 12 + 12*count
        records = []
        for index in range(count):
            mask, value = struct.unpack_from('<Iq', blob, 12 + 12*index)
            assert value % scale == 0
            records.append((mask, value//scale))
        prepared = fock.terms(records)
        for inp, out in ROWS:
            after = {}
            for state, factor in right_q.right_charge_input(inp).items():
                for target, value in fock.source_action(state, prepared).items():
                    after[target] = after.get(target, 0) + factor*value
            image, _ = right_q.left_f_after_t({target: value for target, value in after.items() if value}, pbw, inverse)
            values[(inp, out)].append(image.get(out, 0))
    first = values[(2452, 1641)]
    second = values[(5737, 5739)]
    assert first == geo['selected_independent_rows'][0]['values']
    assert second == geo['selected_independent_rows'][1]['values']
    assert values[(27031, 5739)] == [2*x for x in second]
    assert values[(54817, 26898)] == [2*x for x in first]
    receipt = {'schema': 'p06-grade14-h8-geometric-selected-row-replay-v1',
               'passed': True,
               'rows': [{'input': inp, 'output': out, 'four_geometric_values': values[(inp, out)]}
                        for inp, out in ROWS],
               'operator_order': 'right Q, then T, then left Fhat',
               'input_sha256': {str(path.relative_to(ROOT)): sha(path) for path in paths},
               'scope': 'Direct four-geometric selected-row arithmetic only. The q1 extra and h7 ambient correction are separate.'}
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
