#!/usr/bin/env python3
"""Export both exact theta18 four-form sources at p=z and transverse A3 highest."""

import hashlib
import json
import struct
from collections import defaultdict
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "data/eleven_dimensional_spinor_bridge"
OUT = ROOT / "docs/11d-offshell-work/P06"
TARGET = (2, 2, 2, 2, 0)


def weight(i):
    return tuple(1 if not (i >> (4 - a)) & 1 else -1 for a in range(5))


half = []
for offset in (0, 16):
    sw = [weight(i) for i in range(offset, offset + 16)]
    values = [(0, 0, 0, 0, 0)] * 65536
    for mask in range(1, 65536):
        bit = (mask & -mask).bit_length() - 1
        prior = values[mask & (mask - 1)]
        values[mask] = tuple(prior[a] + sw[bit][a] for a in range(5))
    half.append(values)
right = defaultdict(list)
for mask, w in enumerate(half[1]):
    right[(mask.bit_count(), w)].append(mask)
masks = []
for left, w in enumerate(half[0]):
    need = tuple(TARGET[a] - w[a] for a in range(5))
    masks.extend(left | (r << 16) for r in right.get((18 - left.bit_count(), need), []))
masks.sort()
assert len(masks) == 280014 and len(set(masks)) == len(masks)

spin_weights = [weight(i) for i in range(32)]
lookup = {w: i for i, w in enumerate(spin_weights)}
steps = {}
for root in range(5):
    for direction in (-1, 1):
        delta = [0] * 5
        delta[root] += 2 * direction
        if root < 4:
            delta[root + 1] -= 2 * direction
        steps[root, direction] = [
            lookup.get(tuple(spin_weights[i][a] + delta[a] for a in range(5)))
            for i in range(32)
        ]


def act(state, root, direction):
    result = defaultdict(int)
    step = steps[root, direction]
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


highest = []
transverse = []
for copy in (1, 2):
    fixture = BASE / f"level18_00010_highest_weight_kernel_{copy}.i16le"
    raw = fixture.read_bytes()
    assert len(raw) == 2 * len(masks)
    coefficients = struct.unpack(f"<{len(masks)}h", raw)
    seed = {mask: value for mask, value in zip(masks, coefficients) if value}
    assert seed and all(not act(seed, root, 1) for root in range(5))
    # F_3 sends e4 to e5; F_4 sends e5 to z. Both coefficients are one.
    middle = act(seed, 3, -1)
    image = act(middle, 4, -1)
    assert middle and image
    assert act(middle, 3, 1) == seed
    assert act(image, 4, 1) == {m: 2 * v for m, v in middle.items()}
    highest.append((raw, seed))
    transverse.append(image)

assert transverse[0] != transverse[1]
separate = next((mask, value) for mask, value in transverse[0].items() if not transverse[1].get(mask))
payload = bytearray(b"P06Q1F2!" + struct.pack("<I", 2))
for image in transverse:
    payload.extend(struct.pack("<I", len(image)))
    for mask, value in sorted(image.items()):
        assert -(1 << 63) <= value < (1 << 63)
        payload.extend(struct.pack("<Iq", mask, value))
payload = bytes(payload)
(OUT / "actual-image-a3-q1-theta18-fourform-transverse-two-copy.bin").write_bytes(payload)
report = {
    "schema": "p06-a3-q1-theta18-fourform-transverse-two-copy-v1",
    "source_type": "Lambda4 V, Dynkin 00010",
    "source_fixtures": [
        str((BASE / f"level18_00010_highest_weight_kernel_{copy}.i16le").relative_to(ROOT))
        for copy in (1, 2)
    ],
    "source_fixture_sha256": [hashlib.sha256(raw).hexdigest() for raw, _ in highest],
    "highest_weight_doubled": TARGET,
    "highest_weight_space_columns": len(masks),
    "highest_support": [len(seed) for _, seed in highest],
    "transverse_weight_doubled": [2, 2, 2, 0, 0],
    "lowering_word": [3, 4],
    "transverse_support": [len(image) for image in transverse],
    "raising_checks_per_copy": 7,
    "transverse_independence_witness_mask": separate[0],
    "transverse_independence_witness_copy1": separate[1],
    "transverse_independence_witness_copy2": 0,
    "payload_sha256": hashlib.sha256(payload).hexdigest(),
    "normalization": "K4(v1 wedge v2 wedge v3 wedge v4)=saved seed; K4(z wedge v1 wedge v2 wedge v3)=-F4 F3 seed",
    "gauge_identity": "p wedge (p wedge lambda2)=0, so both four-form channels vanish on the full old gauge image",
    "scope": "Two exact theta18 four-form transverse highest source vectors. No hook channel, M/N product, Fhat image or null physical retention.",
}
(OUT / "actual-image-a3-q1-theta18-fourform-transverse-two-copy.json").write_text(
    json.dumps(report, indent=2, sort_keys=True) + "\n"
)
print(json.dumps(report, indent=2, sort_keys=True))
