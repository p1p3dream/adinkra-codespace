#!/usr/bin/env python3
"""Materialize the Spin10 gauge-highest source vector from both saved A3 copies."""

import hashlib
import json
import struct
from collections import defaultdict
from fractions import Fraction
from itertools import combinations
from math import lcm
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "docs/11d-offshell-work/P06"
SEEDS = ROOT / "data/eleven_dimensional_spinor_bridge"
TARGET = (2, 2, 2, 0, 0)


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
    masks.extend(left | (r << 16) for r in right.get((16 - left.bit_count(), need), []))
masks.sort()
assert len(masks) == 431724

triples = list(combinations(range(11), 3))
gauge_column = triples.index((0, 1, 5))
lazy = json.loads((OUT / "actual-image-a3-two-copy-lazy-pbw.json").read_text())
words = lazy["field_columns"][gauge_column]
assert words == [[[4, 3, 2], 1, 1]]

spin_weights = [weight(i) for i in range(32)]
lookup = {w: i for i, w in enumerate(spin_weights)}
lowering = []
for root in range(5):
    change = [0] * 5
    change[root] -= 2
    if root < 4:
        change[root + 1] += 2
    lowering.append([lookup.get(tuple(spin_weights[i][a] + change[a] for a in range(5))) for i in range(32)])


def lower(state, root):
    out = defaultdict(int)
    step = lowering[root]
    for mask, coeff in state.items():
        active = mask
        while active:
            bit = (active & -active).bit_length() - 1
            active &= active - 1
            to = step[bit]
            if to is None or mask >> to & 1:
                continue
            low, high = sorted((bit, to))
            between = mask & (((1 << high) - 1) ^ ((1 << (low + 1)) - 1))
            out[mask ^ (1 << bit) ^ (1 << to)] += coeff * (-1 if between.bit_count() & 1 else 1)
    return {m: v for m, v in out.items() if v}


states = []
for copy in (1, 2):
    data = (SEEDS / f"level16_00100_highest_weight_kernel_{copy}.i16le").read_bytes()
    coefficients = struct.unpack(f"<{len(masks)}h", data)
    state = {m: c for m, c in zip(masks, coefficients) if c}
    for root in reversed(words[0][0]):
        state = lower(state, root)
    assert state
    states.append(state)

# Check the independent copy-2 full coordinate export at the same field column.
full = (OUT / "actual-image-a3-theta16-full.bin").read_bytes()
assert full[:8] == b"P06A3T16"
position = 12
for col in range(gauge_column + 1):
    count, denominator = struct.unpack_from("<Iq", full, position)
    position += 12
    terms = dict(struct.unpack_from("<Iq", full, position + 12 * i) for i in range(count))
    position += 12 * count
assert denominator == 1 and terms == states[1]

separate = next((m, c) for m, c in states[0].items() if states[1].get(m, 0) == 0)
payload = bytearray(b"P06A3GH1" + struct.pack("<I", 2))
for state in states:
    payload.extend(struct.pack("<I", len(state)))
    for mask, coefficient in sorted(state.items()):
        assert -(1 << 63) <= coefficient < (1 << 63)
        payload.extend(struct.pack("<Iq", mask, coefficient))
payload = bytes(payload)
(OUT / "actual-image-a3-gauge-highest-two-copy.bin").write_bytes(payload)
report = {
    "schema": "p06-a3-gauge-highest-two-copy-v1",
    "momentum_vector_basis_index": 5,
    "gauge_highest_field_triple": [0, 1, 5],
    "field_column": gauge_column,
    "pbw_word": words[0][0],
    "copy_support": [len(state) for state in states],
    "copy_max_abs": [max(map(abs, state.values())) for state in states],
    "source_rank": 2,
    "source_rank_witness_mask": separate[0],
    "source_rank_witness_copy1_coefficient": separate[1],
    "source_rank_witness_copy2_coefficient": 0,
    "copy2_matches_independent_full_export": True,
    "payload_sha256": hashlib.sha256(payload).hexdigest(),
    "scope": "Gauge-highest input images before Fhat120. No gauge Ward or source-constraint result.",
}
(OUT / "actual-image-a3-gauge-highest-two-copy.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
print(json.dumps(report, indent=2, sort_keys=True))
