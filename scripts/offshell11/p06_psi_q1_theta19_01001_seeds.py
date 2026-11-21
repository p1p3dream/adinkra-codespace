#!/usr/bin/env python3
"""Lift both exact theta17 01001 seeds to theta19 with invariant Lefschetz L."""

import hashlib
import json
import struct
from collections import defaultdict
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "data/eleven_dimensional_spinor_bridge"
OUT = ROOT / "docs/11d-offshell-work/P06"
TARGET = (3, 3, 1, 1, 1)


def weight(i):
    return tuple(1 if not (i >> (4 - a)) & 1 else -1 for a in range(5))


spin_weights = [weight(i) for i in range(32)]
half = []
for offset in (0, 16):
    sw = spin_weights[offset : offset + 16]
    values = [(0, 0, 0, 0, 0)] * 65536
    for mask in range(1, 65536):
        bit = (mask & -mask).bit_length() - 1
        prior = values[mask & (mask - 1)]
        values[mask] = tuple(prior[a] + sw[bit][a] for a in range(5))
    half.append(values)
right = defaultdict(list)
for mask, w in enumerate(half[1]):
    right[(mask.bit_count(), w)].append(mask)


def masks_at_degree(degree):
    masks = []
    for left, w in enumerate(half[0]):
        need = tuple(TARGET[a] - w[a] for a in range(5))
        masks.extend(left | (r << 16) for r in right.get((degree - left.bit_count(), need), []))
    masks.sort()
    assert len(masks) == len(set(masks))
    return masks


masks17 = masks_at_degree(17)
masks19 = masks_at_degree(19)
assert len(masks17) == 252162 and len(masks19) == 161432

lookup = {w: i for i, w in enumerate(spin_weights)}
raising = []
for root in range(5):
    delta = [0] * 5
    delta[root] += 2
    if root < 4:
        delta[root + 1] -= 2
    raising.append(
        [lookup.get(tuple(spin_weights[i][a] + delta[a] for a in range(5))) for i in range(32)]
    )


def raise_state(state, root):
    result = defaultdict(int)
    step = raising[root]
    for mask, coefficient in state.items():
        active = mask
        while active:
            bit = (active & -active).bit_length() - 1
            active &= active - 1
            to = step[bit]
            if to is None or mask >> to & 1:
                continue
            low, high = sorted((bit, to))
            between = mask & (((1 << high) - 1) ^ ((1 << (low + 1)) - 1))
            result[mask ^ (1 << bit) ^ (1 << to)] += coefficient * (-1 if between.bit_count() & 1 else 1)
    return {mask: value for mask, value in result.items() if value}


def wedge_sign(first, second):
    assert not first & second
    inversions = sum((second & ((1 << i) - 1)).bit_count() for i in range(32) if first >> i & 1)
    return -1 if inversions & 1 else 1


L = [
    ((1 << a) | (1 << (31 - a)), -1 if (a & 21).bit_count() & 1 else 1)
    for a in range(16)
]
assert all(not raise_state(dict(L), root) for root in range(5))
outputs = []
fixtures = []
for copy in (1, 2):
    fixture = BASE / f"level17_01001_highest_weight_kernel_{copy}.i16le"
    raw = fixture.read_bytes()
    assert len(raw) == 2 * len(masks17)
    coefficients = struct.unpack(f"<{len(masks17)}h", raw)
    source = {mask: value for mask, value in zip(masks17, coefficients) if value}
    assert source and all(not raise_state(source, root) for root in range(5))
    output = defaultdict(int)
    for mask, coefficient in source.items():
        for pair, factor in L:
            if not pair & mask:
                output[pair | mask] += coefficient * factor * wedge_sign(pair, mask)
    output = {mask: value for mask, value in output.items() if value}
    assert output and all(mask.bit_count() == 19 for mask in output)
    assert all(not raise_state(output, root) for root in range(5))
    fixtures.append((fixture, raw, source))
    outputs.append(output)

assert len(outputs[0]) == 145347 and len(outputs[1]) == 5148
assert outputs[0].get(2308690813) == -63 and outputs[1].get(2308690813, 0) == 0
assert outputs[0].get(627947239) == 38 and outputs[1].get(627947239) == -8
assert (-63) * (-8) - 0 * 38 == 504

payload = bytearray(b"P06PS191" + struct.pack("<I", 2))
for output in outputs:
    payload.extend(struct.pack("<I", len(output)))
    for mask, value in sorted(output.items()):
        assert -(1 << 63) <= value < (1 << 63)
        payload.extend(struct.pack("<Iq", mask, value))
payload = bytes(payload)
(OUT / "actual-image-psi-q1-theta19-01001-two-seeds.bin").write_bytes(payload)
report = {
    "schema": "p06-psi-q1-theta19-01001-two-seeds-v1",
    "source_fixture": [str(fixture.relative_to(ROOT)) for fixture, _, _ in fixtures],
    "source_fixture_sha256": [hashlib.sha256(raw).hexdigest() for _, raw, _ in fixtures],
    "source_weight_space_columns": len(masks17),
    "target_weight_space_columns": len(masks19),
    "source_support": [len(source) for _, _, source in fixtures],
    "target_support": [len(output) for output in outputs],
    "source_raising_checks": 10,
    "target_raising_checks": 10,
    "L_raising_checks": 5,
    "rank_two_witness": {"mask_a": 2308690813, "row_a": [-63, 0], "mask_b": 627947239, "row_b": [38, -8], "exact_minor": 504},
    "payload_sha256": hashlib.sha256(payload).hexdigest(),
    "scope": "Exact two-copy theta19 01001 highest seed basis. No transverse Clebsch map, M/N membership, Fhat image, or physical retention.",
}
(OUT / "actual-image-psi-q1-theta19-01001-two-seeds.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
print(json.dumps(report, indent=2, sort_keys=True))
