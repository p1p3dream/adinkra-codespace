#!/usr/bin/env python3
"""Exact opposite Spin10 chirality source for the psi trace Ward candidate."""

from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path

from p06_psi_gamma_traceless_highest import source_step


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "docs/11d-offshell-work/P06"
THREE = OUT / "actual-image-psi-three-copy-gauge-highest.bin"
THREE_SHA = "3f1659a26e19e819c0519c342fa3dd4e43f99dcfac6c3bb2016906dd181ab53c"


def read_states(path):
    data = path.read_bytes()
    if data[:8] != b"P06PS3H1":
        raise AssertionError("three-copy input magic")
    count = struct.unpack_from("<I", data, 8)[0]
    if count != 3:
        raise AssertionError("three-copy count")
    position = 12
    states = []
    for _ in range(count):
        n = struct.unpack_from("<I", data, position)[0]
        position += 4
        states.append(dict(struct.unpack_from("<Iq", data, position + 12 * i)
                           for i in range(n)))
        position += 12 * n
    if position != len(data):
        raise AssertionError("three-copy trailing bytes")
    return states


def main():
    if hashlib.sha256(THREE.read_bytes()).hexdigest() != THREE_SHA:
        raise AssertionError("three-copy source drift")
    _, omega, lefschetz = read_states(THREE)
    omega_other = source_step(omega, 4)
    lefschetz_other = source_step(lefschetz, 4)
    if len(omega_other) != 373686 or len(lefschetz_other) != 6435:
        raise AssertionError("opposite chirality source support")
    combo = {mask: 13 * omega_other.get(mask, 0) + 2560 * lefschetz_other.get(mask, 0)
             for mask in omega_other.keys() | lefschetz_other.keys()}
    combo = {mask: value for mask, value in combo.items() if value}
    if not combo or any(mask.bit_count() != 17 for mask in combo):
        raise AssertionError("opposite chirality source vanished")
    if any(source_step(combo, root, True) for root in range(4)):
        raise AssertionError("not highest for first four D5 roots")
    e4 = lambda state: source_step(state, 3, True)
    e5 = lambda state: source_step(state, 4, True)
    beta_terms = [e5(e5(e4(combo))), e5(e4(e5(combo))), e4(e5(e5(combo)))]
    beta = {}
    for state, factor in zip(beta_terms, (1, -2, 1)):
        for mask, value in state.items():
            beta[mask] = beta.get(mask, 0) + factor * value
    if any(beta.values()):
        raise AssertionError("not highest for fifth D5 root")
    payload = bytearray(b"P06PSGH1" + struct.pack("<I", len(combo)))
    for mask, value in sorted(combo.items()):
        if not -(1 << 63) <= value < 1 << 63:
            raise AssertionError("coefficient overflow")
        payload.extend(struct.pack("<Iq", mask, value))
    path = OUT / "actual-image-psi-trace-opposite-highest.bin"
    path.write_bytes(payload)
    report = {
        "schema": "p06-psi-trace-opposite-highest-v1",
        "three_copy_source_sha256": THREE_SHA,
        "lowering_root": 4,
        "spinor_source_order": ["Omega16 wedge epsilon_1", "L8 wedge epsilon_1"],
        "spinor_source_support": [len(omega_other), len(lefschetz_other)],
        "ward_coefficients_from_first_chirality": [13, 2560],
        "combined_support": len(combo),
        "combined_max_abs": max(map(abs, combo.values())),
        "d5_highest_checks": 5,
        "payload_sha256": hashlib.sha256(payload).hexdigest(),
        "scope": "Opposite Spin10 chirality test input for one ambient Fhat120 psi Ward candidate; no image or constrained-source claim.",
    }
    (OUT / "actual-image-psi-trace-opposite-highest.json").write_text(
        json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": True, "support": len(combo),
                      "payload_sha256": report["payload_sha256"]}))


if __name__ == "__main__":
    main()
