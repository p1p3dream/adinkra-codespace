#!/usr/bin/env python3
"""Export the exact theta17 10001 highest source on transverse 144±."""

import hashlib
import json
import struct
from collections import defaultdict
from pathlib import Path

from p06_psi_gamma_traceless_highest import source_step


root = Path(__file__).resolve().parents[2]
base = root / "docs/11d-offshell-work/P06"
fixture = root / "data/eleven_dimensional_spinor_bridge/level17_10001_highest_weight_kernel.i16le"
expected_fixture_sha = "1fb0a6d1169313ec5c0f5644a75a445b5cb61cbea2e58380fd98231f6879735a"
assert hashlib.sha256(fixture.read_bytes()).hexdigest() == expected_fixture_sha


def weight(i):
    return tuple(1 if not (i >> (4 - axis)) & 1 else -1 for axis in range(5))


weights = [weight(i) for i in range(32)]
half = []
for start in (0, 16):
    values = [(0, 0, 0, 0, 0)] * 65536
    for mask in range(1, 65536):
        bit = (mask & -mask).bit_length() - 1
        old = values[mask & (mask - 1)]
        values[mask] = tuple(old[axis] + weights[start + bit][axis] for axis in range(5))
    half.append(values)
right = defaultdict(list)
for mask, w in enumerate(half[1]):
    right[(mask.bit_count(), w)].append(mask)
target_weight = (3, 1, 1, 1, 1)
masks = []
for left, w in enumerate(half[0]):
    need = tuple(target_weight[axis] - w[axis] for axis in range(5))
    masks.extend(left | (r << 16) for r in right.get((17 - left.bit_count(), need), []))
masks.sort()
assert len(masks) == 388720
raw = fixture.read_bytes()
coefficients = struct.unpack(f"<{len(masks)}h", raw)
plus = {mask: value for mask, value in zip(masks, coefficients) if value}
assert len(plus) == 260267
assert all(not source_step(plus, root, True) for root in range(5))


def weyl(state):
    output = {}
    for mask, value in state.items():
        swapped = ((mask & 0x55555555) << 1) | ((mask & 0xAAAAAAAA) >> 1)
        paired = ((mask & 0x55555555) & ((mask & 0xAAAAAAAA) >> 1)).bit_count()
        odd = (mask & 0xAAAAAAAA).bit_count()
        sign = -1 if (paired + odd) & 1 else 1
        assert swapped not in output
        output[swapped] = sign * value
    return output


minus = weyl(plus)
assert len(minus) == len(plus)
assert all(not source_step(minus, root, True) for root in range(4))
e4 = lambda state: source_step(state, 3, True)
e5 = lambda state: source_step(state, 4, True)
parts = [e5(e5(e4(minus))), e5(e4(e5(minus))), e4(e5(e5(minus)))]
residual = defaultdict(int)
for factor, part in zip((1, -2, 1), parts):
    for mask, value in part.items():
        residual[mask] += factor * value
assert not any(residual.values())


def write(name, state):
    payload = bytearray(b"P06PSGH1" + struct.pack("<I", len(state)))
    for mask, value in sorted(state.items()):
        assert mask.bit_count() == 17 and value
        payload.extend(struct.pack("<Iq", mask, value))
    path = base / f"actual-image-psi-q0-10001-144{name}.bin"
    path.write_bytes(payload)
    return hashlib.sha256(payload).hexdigest()


report = {
    "schema": "p06-psi-q0-10001-144-highest-v1",
    "fixture_sha256": expected_fixture_sha,
    "support": len(plus),
    "max_abs": max(map(abs, plus.values())),
    "raising_checks": {"B5_plus": 5, "D5_minus": 5},
    "plus_payload_sha256": write("plus", plus),
    "minus_payload_sha256": write("minus", minus),
    "relative_to_gauge_column_on_transverse_144": {
        "plus": "11/2 times the highest source",
        "minus": "11/2 times the Weyl-transported highest source",
    },
    "scope": "Exact theta17 10001 B5 highest seed on v1 tensor e0 and Weyl transport to v1 tensor e1. Source normalization relative to the gauge G column is from z e0=(2G+T)/11. No M/N or Fhat test.",
}
(base / "actual-image-psi-q0-10001-144.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
print(json.dumps(report, sort_keys=True))
