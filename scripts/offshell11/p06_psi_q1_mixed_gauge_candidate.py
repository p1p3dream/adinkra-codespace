#!/usr/bin/env python3
"""Correct-grade mixed theta17/theta19 psi gauge candidate at p=z."""

from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "docs/11d-offshell-work/P06"
THREE = OUT / "actual-image-psi-three-copy-gauge-highest.bin"
Q1 = OUT / "actual-image-psi-q1-theta19-gauge-highest.bin"
THREE_SHA = "3f1659a26e19e819c0519c342fa3dd4e43f99dcfac6c3bb2016906dd181ab53c"
Q1_SHA = "c173b608b5d4832d517a7fcd60bce99e3f7d84becc81f005740063e47c439af5"


def decode(path, magic, copies):
    blob = path.read_bytes()
    if blob[:8] != magic or struct.unpack_from("<I", blob, 8)[0] != copies:
        raise AssertionError("source payload ABI")
    at = 12
    result = []
    for _ in range(copies):
        n = struct.unpack_from("<I", blob, at)[0]
        at += 4
        state = dict(struct.unpack_from("<Iq", blob, at + 12 * i) for i in range(n))
        at += 12 * n
        if len(state) != n:
            raise AssertionError("duplicate source mask")
        result.append(state)
    if at != len(blob):
        raise AssertionError("trailing bytes")
    return result


def main():
    if hashlib.sha256(THREE.read_bytes()).hexdigest() != THREE_SHA:
        raise AssertionError("theta17 source drift")
    if hashlib.sha256(Q1.read_bytes()).hexdigest() != Q1_SHA:
        raise AssertionError("theta19 source drift")
    g, _, lefschetz = decode(THREE, b"P06PS3H1", 3)
    q1_blob = Q1.read_bytes()
    if q1_blob[:8] != b"P06PSGH1":
        raise AssertionError("q1 source magic")
    q1_count = struct.unpack_from("<I", q1_blob, 8)[0]
    q1 = dict(struct.unpack_from("<Iq", q1_blob, 12 + 12 * i)
              for i in range(q1_count))
    if len(q1) != q1_count or len(q1_blob) != 12 + 12 * q1_count:
        raise AssertionError("q1 source payload length")
    # Exact two-row candidate relation from the full theta17 three-copy
    # screen and the two pinned theta19 image rows. The GPU must still
    # test every filtered cell before this is called a Ward identity.
    # The theta19 field-to-D conversion reverses sign, unlike theta17.
    factors = [-13, 13440, -21120]
    state = {}
    for source, factor in zip((g, lefschetz, q1), factors):
        for mask, value in source.items():
            state[mask] = state.get(mask, 0) + factor * value
    state = {mask: value for mask, value in state.items() if value}
    grades = {17: 0, 19: 0}
    for mask, value in state.items():
        if mask.bit_count() not in grades or not -(1 << 63) <= value < 1 << 63:
            raise AssertionError("mixed source degree or width")
        grades[mask.bit_count()] += 1
    if not grades[17] or not grades[19]:
        raise AssertionError("missing source grade")
    payload = bytearray(b"P06PSGH1" + struct.pack("<I", len(state)))
    for mask, value in sorted(state.items()):
        payload.extend(struct.pack("<Iq", mask, value))
    path = OUT / "actual-image-psi-q1-mixed-gauge-candidate.bin"
    path.write_bytes(payload)
    report = {
        "schema": "p06-psi-q1-mixed-gauge-candidate-v1",
        "grading": "theta17 q0 and theta19 q1 both have theta degree minus twice momentum degree 17",
        "source_payload_sha256": {"theta17_three_copy": THREE_SHA, "theta19_q1": Q1_SHA},
        "source_order": ["10001 G", "00001 L8", "theta19 00001 L9"],
        "source_factors_at_p_z": factors,
        "theta19_field_to_d_reversal_sign": -1,
        "grade_support": grades,
        "source_support": len(state),
        "source_max_abs": max(map(abs, state.values())),
        "payload_sha256": hashlib.sha256(payload).hexdigest(),
        "scope": "Two-row candidate only until complete Fhat GPU Ward, second chirality, source M/N and full transverse image are checked.",
    }
    (OUT / "actual-image-psi-q1-mixed-gauge-candidate.json").write_text(
        json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": True, "grade_support": grades,
                      "max_abs": report["source_max_abs"],
                      "payload_sha256": report["payload_sha256"]}))


if __name__ == "__main__":
    main()
