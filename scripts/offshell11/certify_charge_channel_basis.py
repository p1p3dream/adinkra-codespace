#!/usr/bin/env python3
"""Exact symmetric-spinor charge basis from the pinned C and gamma words."""
from collections import Counter
from itertools import combinations
from pathlib import Path
import hashlib
import json
import struct

ROOT = Path(__file__).resolve().parents[2]
LAYOUT = json.loads((ROOT / 'docs/11d-offshell-work/P00/legacy-layouts.json').read_text())['formats']['H1760MJ1']
SOURCE = ROOT / LAYOUT['path']
BASE = ROOT / 'docs/11d-offshell-work/P04/charge-channels-20261030'


def permutation(raw):
    assert len(raw) == 1024
    action = []
    for col in range(32):
        entries = [(row, int.from_bytes(raw[row * 32 + col:row * 32 + col + 1], 'little', signed=True))
                   for row in range(32) if raw[row * 32 + col]]
        assert len(entries) == 1 and abs(entries[0][1]) == 1
        action.append(entries[0])
    assert sorted(row for row, _ in action) == list(range(32))
    return action


def product(left, right):
    return [(left[row][0], left[row][1] * sign) for row, sign in right]


def pair_index(a, b):
    assert 0 <= a <= b < 32
    return a * (65 - a) // 2 + b - a


def main():
    assert SOURCE.stat().st_size == LAYOUT['expected_bytes']
    assert hashlib.sha256(SOURCE.read_bytes()).hexdigest() == LAYOUT['sha256']
    with SOURCE.open('rb') as stream:
        stream.seek(8 + 2 * 1024 * 8)
        gamma = [permutation(stream.read(1024)) for _ in range(11)]
        charge = permutation(stream.read(1024))
    identity = [(i, 1) for i in range(32)]
    channels = []
    actions = []
    packed = bytearray()
    for grade in (1, 2, 5):
        for axes in combinations(range(11), grade):
            word = identity
            for axis in axes:
                word = product(word, gamma[axis])
            action = product(charge, word)
            for col, (row, sign) in enumerate(action):
                back_row, back_sign = action[row]
                assert back_row == col and back_sign == sign
                packed.extend(struct.pack('<ii', pair_index(min(row, col), max(row, col)), sign))
            channels.append({'grade': grade, 'axes': list(axes)})
            actions.append(action)
    assert len(actions) == 528 and len(packed) == 528 * 32 * 8
    for i, left in enumerate(actions):
        for j in range(i, len(actions)):
            right = actions[j]
            inner = sum(sign * right[col][1] for col, (row, sign) in enumerate(left)
                        if row == right[col][0])
            assert inner == (32 if i == j else 0), (i, j, inner)
    BASE.mkdir(parents=True, exist_ok=True)
    (BASE / 'channel-edges.bin').write_bytes(packed)
    receipt = {'schema': 'offshell11-p04-charge-channel-basis-v1',
               'input_sha256': LAYOUT['sha256'],
               'grades': {'1': 11, '2': 55, '5': 462},
               'symmetric_charge_pair_dimension': 528,
               'basis_gram': '32 I_528 under full 32-by-32 Frobenius pairing',
               'channel_order': channels,
               'edge_format': 'for each channel and spinor column, signed pair index as little-endian i32 pair_index, i32 sign; off-diagonal pairs appear twice',
               'channel_edges_sha256': hashlib.sha256(packed).hexdigest(),
               'edge_pair_index_histogram': dict(sorted(Counter(struct.unpack_from('<i', packed, 8 * k)[0]
                                                              for k in range(528 * 32)).items()))}
    (BASE / 'basis.json').write_text(json.dumps(receipt, indent=2, sort_keys=True) + '\n')
    print(json.dumps({k: v for k, v in receipt.items() if k not in ('channel_order', 'edge_pair_index_histogram')}, sort_keys=True))


if __name__ == '__main__':
    main()
