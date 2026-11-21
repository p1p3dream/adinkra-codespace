#!/usr/bin/env python3
"""Join sealed theta16 00100 highest seeds to the canonical weight-mask basis."""

import hashlib
import json
import struct
from collections import defaultdict
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "data/eleven_dimensional_spinor_bridge"
OUT = ROOT / "docs/11d-offshell-work/P06"
TARGET = (2, 2, 2, 0, 0)


def weight(index):
    return tuple(1 if not (index >> (4 - a)) & 1 else -1 for a in range(5))


half = []
for offset in (0, 16):
    weights = [weight(i) for i in range(offset, offset + 16)]
    states = [(0, 0, 0, 0, 0)] * 65536
    for mask in range(1, 65536):
        bit = (mask & -mask).bit_length() - 1
        prior = states[mask & (mask - 1)]
        states[mask] = tuple(prior[a] + weights[bit][a] for a in range(5))
    half.append(states)
right = defaultdict(list)
for mask, w in enumerate(half[1]):
    right[(mask.bit_count(), w)].append(mask)
masks = []
for left, w in enumerate(half[0]):
    need = tuple(TARGET[a] - w[a] for a in range(5))
    for r in right.get((16 - left.bit_count(), need), []):
        masks.append(left | (r << 16))
masks.sort()
assert len(masks) == 431724 and len(set(masks)) == len(masks)

saved = []
for copy in (1, 2):
    path = BASE / f"level16_00100_highest_weight_kernel_{copy}.i16le"
    data = path.read_bytes()
    assert len(data) == 2 * len(masks)
    coefficients = struct.unpack(f"<{len(masks)}h", data)
    vector = {m: c for m, c in zip(masks, coefficients) if c}
    saved.append((data, vector))
assert len(saved[0][1]) == 410860
assert len(saved[1][1]) == 6864
payload = bytearray(b"P06A3GH1" + struct.pack("<I", 2))
for _, vector in saved:
    payload.extend(struct.pack("<I", len(vector)))
    for mask, coefficient in sorted(vector.items()):
        payload.extend(struct.pack("<Iq", mask, coefficient))
payload = bytes(payload)
(OUT / "actual-image-a3-transverse-highest-two-copy.bin").write_bytes(payload)

independent_data = (OUT / "actual-image-a3-theta16-highest.bin").read_bytes()
assert independent_data[:8] == b"P06A3H16"
n = struct.unpack_from("<I", independent_data, 8)[0]
independent = dict(struct.unpack_from("<Iq", independent_data, 12 + 12 * k) for k in range(n))
assert saved[1][1] == independent or saved[1][1] == {m: -c for m, c in independent.items()}
scale = 1 if saved[1][1] == independent else -1
separation = next((m, c) for m, c in saved[0][1].items() if not saved[1][1].get(m))
report = {
    "schema": "p06-saved-theta16-00100-seed-join-v1",
    "weight": list(TARGET),
    "weight_basis_dimension": len(masks),
    "copy1_support": len(saved[0][1]),
    "copy2_support": len(saved[1][1]),
    "copy1_sha256": hashlib.sha256(saved[0][0]).hexdigest(),
    "copy2_sha256": hashlib.sha256(saved[1][0]).hexdigest(),
    "copy2_relative_to_independent_lefschetz_seed": scale,
    "transverse_highest_payload_sha256": hashlib.sha256(payload).hexdigest(),
    "independence_witness_mask": separation[0],
    "independence_witness_copy1_coefficient": separation[1],
    "independence_witness_copy2_coefficient": 0,
    "scope": "Exact highest-seed alignment only, not full gauge Ward or constrained-source membership.",
}
(OUT / "actual-image-a3-saved-seed-join.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
print(json.dumps(report, indent=2, sort_keys=True))
