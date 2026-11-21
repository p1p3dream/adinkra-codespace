#!/usr/bin/env python3
"""Exact selected-column F(1) probe for the unit-rotated grade24 h=3 source."""

from __future__ import annotations

import hashlib
import json
import struct
from collections import defaultdict
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-unit-spin-rotor-bridge.bin"
SOURCE_SHA = "08b25b7ab1ce630fff2f85aa2e05795890b214f813a078769270cb69ddbae857"
PBW = ROOT / "results/primitive_scalar_pbw_v2/device.json.bin"
PBW_SHA = "8b21d63ce1dc31604a6c96f4344e43d22e9ed257fbefa1e383e4d424886a24d5"
ROTOR_RECEIPT = ROOT / "docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-unit-spin-rotor-bridge.json"
ROTOR_SHA = "72060819d36a167745eb7463fa2766881ca0852ebcc86a71f176113dda7e421a"
GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
GAMMA_SHA = "330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b"
OUT = ROOT / "docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-radical-obstruction.json"


def metric(a):
    return 1 if ((a & 21).bit_count() + a.bit_count()) & 1 else -1


def load_source():
    blob = SOURCE.read_bytes()
    assert hashlib.sha256(blob).hexdigest() == SOURCE_SHA
    assert blob[:8] == b"P06A4U01"
    assert struct.unpack_from("<I", blob, 8)[0] == 16
    offset = 12
    blocks = {}
    for expected_h in (3, 5, 7):
        h, count = struct.unpack_from("<II", blob, offset)
        offset += 8
        assert h == expected_h
        records = [struct.unpack_from("<Iq", blob, offset + 12 * i) for i in range(count)]
        offset += count * 12
        blocks[h] = records
    assert offset == len(blob)
    assert [len(blocks[h]) for h in (3, 5, 7)] == [1512, 184, 1512]
    return blocks[3]


def bitreverse32(x):
    return int(f"{x:032b}"[::-1], 2)


def terms(records):
    result = []
    for mask, coefficient in records:
        a = mask & 65535
        b = bitreverse32(mask) & 65535
        ann, cre, both = a & ~b, b & ~a, a & b
        parity = both
        inversions = 0
        scale = 1
        for k in range(16):
            if (ann | cre) >> k & 1:
                parity ^= (1 << k) - 1
            if (ann | both) >> k & 1:
                scale *= metric(k)
            if b >> k & 1:
                inversions += (a >> (k + 1)).bit_count() + (b >> (k + 1)).bit_count()
        scale *= 1 << ann.bit_count()
        if inversions & 1:
            scale = -scale
        result.append((ann, cre, parity, coefficient * scale))
    return result


def source_action(state, prepared):
    out = defaultdict(int)
    for ann, cre, parity, scale in prepared:
        if state & ann != ann or state & cre:
            continue
        target = state ^ (ann | cre)
        out[target] += -scale if (state & parity).bit_count() & 1 else scale
    return {key: value for key, value in out.items() if value}


def generator_action(generator, state):
    bit = generator if generator < 16 else 31 - generator
    occupied = bool(state >> bit & 1)
    annihilator = generator < 16
    if occupied != annihilator:
        return 0, state
    sign = -1 if (state & ((1 << bit) - 1)).bit_count() & 1 else 1
    if annihilator:
        sign *= 2 * metric(bit)
    return sign, state ^ (1 << bit)


def direct_term_action(mask, state):
    sequence = []
    for bit in range(16):
        if mask >> bit & 1:
            sequence.append(bit)
        if mask >> (31 - bit) & 1:
            sequence.append(31 - bit)
    inversions = sum(sequence[i] > sequence[j]
                     for i in range(len(sequence)) for j in range(i + 1, len(sequence)))
    coefficient = -1 if inversions & 1 else 1
    target = state
    for bit in range(15, -1, -1):
        ann = bool(mask >> bit & 1)
        cre = bool(mask >> (31 - bit) & 1)
        if ann and cre:
            coefficient *= metric(bit) * (-1 if target >> bit & 1 else 1)
        elif ann or cre:
            step, target = generator_action(bit if ann else 31 - bit, target)
            if not step:
                return 0, target
            coefficient *= step
    return coefficient, target


def verify_paired_antisymmetry(records, prepared, states):
    checks = 0
    for state in states:
        for (mask, coefficient), term in zip(records, prepared):
            ann, cre, parity, scale = term
            closed = 0
            target = state ^ (ann | cre)
            if state & ann == ann and not state & cre:
                closed = -scale if (state & parity).bit_count() & 1 else scale
            direct, direct_target = direct_term_action(mask, state)
            if direct:
                assert direct_target == target
            assert coefficient * direct == closed
            checks += 1
    return checks


def charge(state):
    return -sum(-1 if a.bit_count() & 1 else 1
                for a in range(16) if state >> a & 1)


def load_pbw():
    blob = PBW.read_bytes()
    assert hashlib.sha256(blob).hexdigest() == PBW_SHA
    assert blob[:8] == b"OMEGAPB1"
    states = struct.unpack_from("<65536I", blob, 64)
    starts = struct.unpack_from("<65536I", blob, 64 + 65536 * 4)
    sizes = struct.unpack_from("<65536I", blob, 64 + 65536 * 8)
    offsets = struct.unpack_from("<65536I", blob, 64 + 65536 * 12)
    matrix_offset = 64 + 65536 * 20
    assert len(blob) >= matrix_offset + 3140062 * 8
    matrix = memoryview(blob)[matrix_offset:matrix_offset + 3140062 * 8].cast("q")
    return states, starts, sizes, offsets, matrix


def image_column(index, prepared, pbw):
    states, starts, sizes, offsets, matrix = pbw
    assert abs(charge(states[index])) == 6
    first, size = starts[index], sizes[index]
    j = index - first
    output = defaultdict(int)
    nonzero_projector = 0
    for mid in range(first, first + size):
        numerator = matrix[offsets[mid] + j]
        assert numerator % 256 == 0
        factor = numerator // 256 + (660 if mid == index else 0)
        if not factor:
            continue
        nonzero_projector += 1
        for state, coefficient in source_action(states[mid], prepared).items():
            output[state] += factor * coefficient
    return {key: value for key, value in output.items() if value}, nonzero_projector


def rotor_charge_canary():
    assert hashlib.sha256(ROTOR_RECEIPT.read_bytes()).hexdigest() == ROTOR_SHA
    assert hashlib.sha256(GAMMA.read_bytes()).hexdigest() == GAMMA_SHA
    flat = struct.unpack_from("<11264h", GAMMA.read_bytes(), 72)
    gamma = np.array(flat, dtype=np.int64).reshape(11, 32, 32)
    rotor = np.eye(32, dtype=np.int64) + gamma[0] @ (gamma[1] + gamma[6])
    assert [(i, int(rotor[i, 0])) for i in range(32) if rotor[i, 0]] == [(0, 1), (16, -1)]


def radical_action(image):
    out = defaultdict(int)
    for state, coefficient in image.items():
        for generator, sign in ((0, 1), (16, -1)):
            step, target = generator_action(generator, state)
            if step:
                out[target] += sign * step * coefficient
    return {key: value for key, value in out.items() if value}


def main():
    rotor_charge_canary()
    records = load_source()
    prepared = terms(records)
    pbw = load_pbw()
    index = 7694
    assert pbw[0][index] == 38632 and charge(pbw[0][index]) == -6
    first = pbw[1][index]
    j = index - first
    contributing = [
        (mid, pbw[0][mid], pbw[4][pbw[3][mid] + j] // 256 + (660 if mid == index else 0))
        for mid in range(first, first + pbw[2][index])
        if pbw[4][pbw[3][mid] + j] // 256 + (660 if mid == index else 0)
    ]
    assert contributing == [(7694, 38632, 660), (7748, 59542, 660)]
    direct_checks = verify_paired_antisymmetry(records, prepared, [x[1] for x in contributing])
    assert direct_checks == 3024
    image, nonzero = image_column(index, prepared, pbw)
    assert nonzero == 2
    assert image == {
        5866: 10137600,
        10390: -113541120,
        38635: -28385280,
        43159: 10137600,
    }
    radical = radical_action(image)
    assert radical == {38634: 46632960, 43158: 93265920}
    receipt = {
        "schema": "p06-grade24-h3-type768-radical-obstruction-v1",
        "passed": True,
        "input_sha256": {
            str(SOURCE.relative_to(ROOT)): SOURCE_SHA,
            str(PBW.relative_to(ROOT)): PBW_SHA,
            str(ROTOR_RECEIPT.relative_to(ROOT)): ROTOR_SHA,
            str(GAMMA.relative_to(ROOT)): GAMMA_SHA,
        },
        "source_h3_scaled16_terms": len(records),
        "paired_antisymmetry_direct_checks": direct_checks,
        "selected_Fock_column": [index, pbw[0][index], charge(pbw[0][index])],
        "P6_A_plus_660_support": contributing,
        "F1_image_scaled16": sorted(image.items()),
        "radical_numerator": "g0-g16 = sqrt(2) times rotated formal highest r0",
        "radical_F1_image_scaled16_sqrt2": sorted(radical.items()),
        "type768_reason": "B=v2 wedge v3 wedge v4 is Spin9 highest 84; formal r0 is highest 16; their product has doubled highest weight (3,3,3,1), occurring only in 768 within 84 tensor 16.",
        "scope": "Nonzero full-image type768 radical target at h3. The constrained correction-space exclusion is a separate exact N_old rank2 receipt. The selector obstruction requires combining both with the split-frame h grading.",
    }
    OUT.write_text(json.dumps(receipt, indent=2) + "\n")
    print(OUT)
    print(hashlib.sha256(OUT.read_bytes()).hexdigest())


if __name__ == "__main__":
    main()
