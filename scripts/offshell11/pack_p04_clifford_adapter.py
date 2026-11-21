#!/usr/bin/env python3
"""Pack the sampled internal-variance fit for full GPU coefficient validation."""
from pathlib import Path
import hashlib
import json
import struct

from certify_charge_channel_basis import permutation, product

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'docs/11d-offshell-work/P04/charge-channels-20261030'
LAYOUT = json.loads((ROOT / 'docs/11d-offshell-work/P00/legacy-layouts.json').read_text())['formats']['H1760MJ1']
BASIS = json.loads((BASE / 'basis.json').read_text())
INTERTWINER = json.loads((BASE / 'clifford-intertwiner-basis.json').read_text())
FIT = json.loads((BASE / 'variance-fit.json').read_text())


def action_bytes(actions):
    return bytes(v & 255 for action in actions for entry in action for v in entry)


def main():
    raw = (ROOT / LAYOUT['path']).read_bytes()
    assert hashlib.sha256(raw).hexdigest() == LAYOUT['sha256']
    offset = 8 + 2 * 1024 * 8
    gamma = [permutation(raw[offset + 1024 * i:offset + 1024 * (i + 1)]) for i in range(11)]
    identity = [(i, 1) for i in range(32)]
    forms = []
    form_signs = []
    for channel in BASIS['channel_order']:
        axes = channel['axes']
        action = identity
        for axis in axes:
            action = product(action, gamma[axis])
        forms.append(action)
        form_signs.append(-1 if 0 in axes else 1)
    assert len(forms) == 528
    counts = []
    orders = bytearray()
    coefficients = []
    for group, fit_group in zip(INTERTWINER['results'], FIT['results']):
        assert group['charge_form_degree'] == fit_group['grade']
        candidates = [x for x in fit_group['candidates'] if x['bad'] == 0]
        assert len(candidates) == 1 and candidates[0]['mask'] == 10
        values = [int(x) for x in candidates[0]['coefficients']]
        selected = group['selected_product_orders']
        assert len(values) == len(selected) == group['character_upper_bound']
        counts.append(len(selected))
        for order in selected + [[255] * 4 for _ in range(14 - len(selected))]:
            orders.extend(order)
        coefficients.extend(values + [0] * (14 - len(values)))
    assert counts == [10, 13, 14] and len(orders) == 3 * 14 * 4
    data = (b'P04ADP1\0' + action_bytes(gamma) + action_bytes(forms) +
            bytes(x & 255 for x in form_signs) + bytes(counts) + orders +
            struct.pack('<' + 'i' * len(coefficients), *coefficients))
    assert len(data) == 35371
    path = BASE / 'clifford-adapter.bin'
    path.write_bytes(data)
    receipt = {'schema': 'offshell11-p04-clifford-adapter-pack-v1',
               'source_sha256': LAYOUT['sha256'],
               'basis_manifest_sha256': hashlib.sha256((BASE / 'basis.json').read_bytes()).hexdigest(),
               'intertwiner_manifest_sha256': hashlib.sha256((BASE / 'clifford-intertwiner-basis.json').read_bytes()).hexdigest(),
               'variance_fit_sha256': hashlib.sha256((BASE / 'variance-fit.json').read_bytes()).hexdigest(),
               'mask': 10, 'counts': counts, 'coefficient_max_abs': max(abs(x) for x in coefficients),
               'packed_bytes': len(data), 'packed_sha256': hashlib.sha256(data).hexdigest(),
               'layout': '8-byte magic; 11x32 gamma actions as signed i8(to,sign); 528x32 form actions; 528 signed i8 form eta signs; 3 u8 counts; 3x14x4 u8 orders; 3x14 i32 coefficients'}
    (BASE / 'clifford-adapter-pack.json').write_text(json.dumps(receipt, indent=2, sort_keys=True) + '\n')
    print(json.dumps(receipt, sort_keys=True))


if __name__ == '__main__':
    main()
