#!/usr/bin/env python3
"""Compare complete q1-extra rotor expansion with independent selected dual rows."""
from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / 'docs/11d-offshell-work/P06'
SOURCE = P06 / 'actual-image-curvature-fourform-grade14-q1-theta16-00100-copy1-h8-forward-numerator.bin'
DUAL = P06 / 'actual-image-curvature-fourform-grade14-h8-q1-dual-target-probe.json'
OUT = P06 / 'actual-image-curvature-fourform-grade14-h8-q1extra-forward-dual-crosscheck.json'


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    blob = SOURCE.read_bytes()
    assert blob[:8] == b'P06F14O1'
    count = struct.unpack_from('<I', blob, 8)[0]
    assert len(blob) == 12 + 12 * count
    records = []
    for index in range(count):
        mask, value = struct.unpack_from('<Iq', blob, 12 + 12 * index)
        assert value % 256 == 0
        records.append((mask, value // 256))
    prepared = fock.terms(records)
    pbw = fock.load_pbw()
    inverse = {state: index for index, state in enumerate(pbw[0])}
    dual = json.loads(DUAL.read_text())
    targets = {}
    for row in dual['rows']:
        targets.setdefault(row['input'], []).append(row)
    results = []
    for inp, selected in sorted(targets.items()):
        after = {}
        for state, factor in right_q.right_charge_input(inp).items():
            for target, value in fock.source_action(state, prepared).items():
                after[target] = after.get(target, 0) + factor * value
        after = {key: value for key, value in after.items() if value}
        image, _ = right_q.left_f_after_t(after, pbw, inverse)
        for row in selected:
            actual = image.get(row['output'], 0)
            expected = row['values'][1]
            assert actual == expected, (inp, row['output'], actual, expected)
            results.append({'input': inp, 'output': row['output'],
                            'actual': actual, 'expected': expected,
                            'after_t_support': len(after), 'image_support': len(image)})
        print(inp, len(after), len(image), flush=True)
    receipt = {'schema': 'p06-grade14-h8-q1extra-forward-dual-crosscheck-v1',
               'passed': True, 'source_terms': count, 'scale': 256,
               'rows': results, 'operator_order': 'right Q, then T, then left Fhat',
               'input_sha256': {str(path.relative_to(ROOT)): sha(path)
                                for path in (SOURCE, DUAL, fock.PBW, fock.GAMMA)},
               'scope': 'Complete forward exterior rotor source compared on all saved selected dual target rows; not an all-column target or selector audit.'}
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
