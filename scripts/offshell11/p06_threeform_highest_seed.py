#!/usr/bin/env python3
"""Exact first theta16 three-form highest vector from theta2 and Lefschetz raising."""

import hashlib
import json
import struct
from collections import defaultdict
from itertools import combinations
from math import factorial
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "docs/11d-offshell-work/P06"


def weight(i):
    return tuple(1 if not (i >> (4 - a)) & 1 else -1 for a in range(5))


def root(r):
    return tuple(2 if a == r else (-2 if r < 4 and a == r + 1 else 0) for a in range(5))


def wedge_sign(a, b):
    assert not a & b
    inversions = sum((b & ((1 << i) - 1)).bit_count() for i in range(32) if a >> i & 1)
    return -1 if inversions & 1 else 1


def wedge(left, right):
    out = defaultdict(int)
    for a, av in left.items():
        for b, bv in right.items():
            if not a & b:
                out[a | b] += av * bv * wedge_sign(a, b)
    return {m: v for m, v in out.items() if v}


def raise_root(poly, r):
    out = defaultdict(int)
    rw = root(r)
    lookup = {weight(i): i for i in range(32)}
    for mask, coeff in poly.items():
        for frm in range(32):
            if not mask >> frm & 1:
                continue
            to = lookup.get(tuple(weight(frm)[a] + rw[a] for a in range(5)))
            if to is None or mask >> to & 1:
                continue
            low, high = sorted((frm, to))
            inside = mask & (((1 << high) - 1) ^ ((1 << (low + 1)) - 1))
            out[mask ^ (1 << frm) ^ (1 << to)] += coeff * (-1 if inside.bit_count() & 1 else 1)
    return {m: v for m, v in out.items() if v}


theta2 = {(1 << 0) | (1 << 3): 1, (1 << 1) | (1 << 2): -1}
L = {(1 << a) | (1 << (31 - a)): (-1 if (a & 21).bit_count() & 1 else 1) for a in range(16)}
assert all(not raise_root(theta2, r) for r in range(5))
assert all(not raise_root(L, r) for r in range(5))

# Direct divided-power expansion, using commutation of disjoint even pairs.
direct = defaultdict(int)
for subset in combinations(range(16), 7):
    pair_mask, pair_coeff = 0, 1
    for a in subset:
        p = (1 << a) | (1 << (31 - a))
        pair_coeff *= L[p] * wedge_sign(pair_mask, p)
        pair_mask |= p
    for base_mask, base_coeff in theta2.items():
        if not base_mask & pair_mask:
            direct[base_mask | pair_mask] += base_coeff * pair_coeff * wedge_sign(base_mask, pair_mask)
direct = {m: v for m, v in direct.items() if v}

# Independent recurrence for theta2 wedge L^7 / 7!.
iterated = theta2
for power in range(1, 8):
    raw = wedge(iterated, L)
    assert all(v % power == 0 for v in raw.values())
    iterated = {m: v // power for m, v in raw.items()}
assert direct == iterated
assert direct and all(m.bit_count() == 16 for m in direct)
assert all(not raise_root(direct, r) for r in range(5))
assert all(tuple(sum(weight(i)[a] for i in range(32) if mask >> i & 1) for a in range(5)) == (2, 2, 2, 0, 0) for mask in direct)

payload = b"P06A3H16" + struct.pack("<I", len(direct))
payload += b"".join(struct.pack("<Iq", mask, value) for mask, value in sorted(direct.items()))
path = OUT / "actual-image-a3-theta16-highest.bin"
path.write_bytes(payload)
receipt = {
    "schema": "p06-a3-theta16-highest-v1",
    "source": "theta2 00100 highest (theta0 theta3 - theta1 theta2) wedged with L^7/7!",
    "lefschetz_pair_count": len(L),
    "theta16_support": len(direct),
    "theta16_max_abs": max(abs(v) for v in direct.values()),
    "theta16_first_term": list(sorted(direct.items())[0]),
    "five_simple_raising_residuals": [len(raise_root(direct, r)) for r in range(5)],
    "direct_vs_iterated_equal": direct == iterated,
    "payload_sha256": hashlib.sha256(payload).hexdigest(),
    "scope": "One normalized highest vector in the theta16 00100 isotypic space, not a full 165-column map or the second copy.",
}
(OUT / "actual-image-a3-theta16-highest.json").write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
print(json.dumps(receipt, indent=2, sort_keys=True))
