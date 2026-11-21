#!/usr/bin/env python3
"""Opposite Spin10 chirality of the correct-grade mixed psi gauge candidate."""

from __future__ import annotations

import hashlib
import json
import struct
from collections import defaultdict
from pathlib import Path

from p06_psi_gamma_traceless_highest import WEIGHTS, field_step, source_step


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "docs/11d-offshell-work/P06"
ARCHIVE = ROOT / "data/eleven_dimensional_spinor_bridge/level17_10001_highest_weight_kernel.i16le"
THREE = OUT / "actual-image-psi-three-copy-gauge-highest.bin"
Q1 = OUT / "actual-image-psi-q1-theta19-gauge-highest.bin"
ARCHIVE_SHA = "1fb0a6d1169313ec5c0f5644a75a445b5cb61cbea2e58380fd98231f6879735a"
THREE_SHA = "3f1659a26e19e819c0519c342fa3dd4e43f99dcfac6c3bb2016906dd181ab53c"
Q1_SHA = "c173b608b5d4832d517a7fcd60bce99e3f7d84becc81f005740063e47c439af5"
WORDS = [(0, 1, 2, 3, 4, 4), (0, 1, 2, 4, 3, 4),
         (0, 1, 4, 3, 2, 4), (0, 4, 3, 2, 1, 4), (4, 3, 2, 1, 0, 4)]
COEFF_SCALED2 = [-1, -8, 6, -4, 2]


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_three(path):
    data = path.read_bytes()
    if data[:8] != b"P06PS3H1" or struct.unpack_from("<I", data, 8)[0] != 3:
        raise AssertionError("three-copy ABI")
    at, states = 12, []
    for _ in range(3):
        n = struct.unpack_from("<I", data, at)[0]
        at += 4
        states.append(dict(struct.unpack_from("<Iq", data, at + 12 * i) for i in range(n)))
        at += 12 * n
    if at != len(data):
        raise AssertionError("three-copy trailing bytes")
    return states


def read_one(path):
    data = path.read_bytes()
    if data[:8] != b"P06PSGH1":
        raise AssertionError("one-copy ABI")
    n = struct.unpack_from("<I", data, 8)[0]
    if len(data) != 12 + 12 * n:
        raise AssertionError("one-copy length")
    return dict(struct.unpack_from("<Iq", data, 12 + 12 * i) for i in range(n))


def source_highest_seed():
    half = []
    for offset in (0, 16):
        values = [(0, 0, 0, 0, 0)] * 65536
        for mask in range(1, 65536):
            bit = (mask & -mask).bit_length() - 1
            previous = values[mask & (mask - 1)]
            values[mask] = tuple(previous[a] + WEIGHTS[offset + bit][a] for a in range(5))
        half.append(values)
    right = defaultdict(list)
    for mask, weight in enumerate(half[1]):
        right[mask.bit_count(), weight].append(mask)
    target = (3, 1, 1, 1, 1)
    masks = []
    for left, weight in enumerate(half[0]):
        need = tuple(target[a] - weight[a] for a in range(5))
        masks.extend(left | (r << 16) for r in right.get((17 - left.bit_count(), need), ()))
    masks.sort()
    if len(masks) != 388720:
        raise AssertionError("highest weight basis")
    coefficients = struct.unpack(f"<{len(masks)}h", ARCHIVE.read_bytes())
    seed = {mask: value for mask, value in zip(masks, coefficients) if value}
    if len(seed) != 260267 or any(source_step(seed, root, True) for root in range(5)):
        raise AssertionError("archived 10001 highest seed")
    return seed


def combination(states, coefficients):
    out = defaultdict(int)
    for state, factor in zip(states, coefficients):
        for key, value in state.items():
            out[key] += factor * value
    return {key: value for key, value in out.items() if value}


def descend(seed):
    cache = {(): seed}
    states = []
    for word in WORDS:
        for length in range(1, len(word) + 1):
            prefix = word[:length]
            if prefix not in cache:
                cache[prefix] = source_step(cache[prefix[:-1]], prefix[-1])
        states.append(cache[word])
    return combination(states, COEFF_SCALED2)


def main():
    if (sha(ARCHIVE), sha(THREE), sha(Q1)) != (ARCHIVE_SHA, THREE_SHA, Q1_SHA):
        raise AssertionError("source fixture drift")
    field_high = {(0, 0): 1}
    field_desc = []
    for word in WORDS:
        state = field_high
        for root in word:
            state = field_step(state, root)
        field_desc.append(state)
    g2 = combination(field_desc, COEFF_SCALED2)
    expected_g2 = {(6, 0): 2, (5, 1): -10, (3, 3): -2,
                   (2, 5): 2, (1, 9): -2, (0, 17): 2}
    if g2 != expected_g2:
        raise AssertionError("opposite 10001 field projection")
    trace0 = {(5, 0): 1, (4, 1): -2, (3, 2): 2,
              (2, 4): -2, (1, 8): 2, (0, 16): -2}
    trace1 = field_step(trace0, 4)
    if any(-g2.get(key, 0) - trace1.get(key, 0) != 11 * int(key == (5, 1))
           for key in set(g2) | set(trace1) | {(5, 1)}):
        raise AssertionError("opposite gauge field decomposition")
    # z tensor e1 = -(1/11) G_scaled2 -(1/11) T1.
    # The correct q1 symmetric spinor projection is +(1/11) S1.
    seed = source_highest_seed()
    g2_source = descend(seed)
    _, _, lefschetz0 = read_three(THREE)
    q10 = read_one(Q1)
    lefschetz1 = source_step(lefschetz0, 4)
    q11 = source_step(q10, 4)
    # Theta19 has field-to-D reversal sign -1. The opposite gauge source
    # factors are those of the physical field map, before that conversion.
    factors = [13, -26880, -42240]
    mixed = combination([g2_source, lefschetz1, q11], factors)
    if not mixed:
        raise AssertionError("opposite mixed source vanished")
    grades = {17: 0, 19: 0}
    for mask, value in mixed.items():
        if mask.bit_count() not in grades or not -(1 << 63) <= value < 1 << 63:
            raise AssertionError("mixed source grade or width")
        grades[mask.bit_count()] += 1
    if any(source_step(mixed, root, True) for root in range(4)):
        raise AssertionError("not first-four D5 highest")
    e4 = lambda x: source_step(x, 3, True)
    e5 = lambda x: source_step(x, 4, True)
    if combination([e5(e5(e4(mixed))), e5(e4(e5(mixed))), e4(e5(e5(mixed)))], [1, -2, 1]):
        raise AssertionError("not fifth D5 highest")
    payload = bytearray(b"P06PSGH1" + struct.pack("<I", len(mixed)))
    for mask, value in sorted(mixed.items()):
        payload.extend(struct.pack("<Iq", mask, value))
    path = OUT / "actual-image-psi-q1-mixed-opposite-highest.bin"
    path.write_bytes(payload)
    report = {
        "schema": "p06-psi-q1-mixed-opposite-highest-v1",
        "source_fixtures_sha256": {"theta17_10001": ARCHIVE_SHA,
                                   "theta17_three_copy": THREE_SHA, "theta19_q1": Q1_SHA},
        "source_order": ["10001 G_scaled2", "00001 L8 epsilon1", "theta19 00001 L9 epsilon1"],
        "source_factors": factors,
        "theta19_field_to_d_reversal_sign": -1,
        "field_gauge_decomposition": "z tensor e1 = -G_scaled2/11 - T1/11; z squared tensor e1 has S1 coefficient 1/11",
        "grade_support": grades,
        "source_support": len(mixed),
        "source_max_abs": max(map(abs, mixed.values())),
        "source_d5_highest_checks": 5,
        "payload_sha256": hashlib.sha256(payload).hexdigest(),
        "scope": "Opposite chirality correct-grade psi q1 mixed gauge input before Fhat; no image/source-constraint result.",
    }
    (OUT / "actual-image-psi-q1-mixed-opposite-highest.json").write_text(
        json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": True, "grade_support": grades,
                      "max_abs": report["source_max_abs"],
                      "payload_sha256": report["payload_sha256"]}))


if __name__ == "__main__":
    main()
