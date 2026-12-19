#!/usr/bin/env python3
"""Exact theta21 L10 spinor highest for the q2 gravitino inventory."""

from __future__ import annotations

import hashlib
import itertools
import json
import struct
from pathlib import Path

from p06_psi_gamma_traceless_highest import WEIGHTS, source_step


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "docs/11d-offshell-work/P06"


def wedge_sign(left: int, right: int) -> int:
    if left & right:
        raise AssertionError("overlapping wedge")
    inversions = sum((right & ((1 << bit) - 1)).bit_count()
                     for bit in range(32) if left >> bit & 1)
    return -1 if inversions & 1 else 1


def main():
    inventory = json.loads((OUT / "actual-image-psi-q2-hom-inventory.json").read_text())
    if inventory["theta21_relevant_multiplicities"]["00001"] != 1:
        raise AssertionError("theta21 spinor multiplicity")
    pairs = [(1 << a) | (1 << (31 - a)) for a in range(16)]
    signs = [(-1 if (a & 21).bit_count() & 1 else 1) for a in range(16)]
    state = {}
    for subset in itertools.combinations(range(1, 16), 10):
        mask, coefficient = 1, 1
        for a in subset:
            coefficient *= signs[a] * wedge_sign(mask, pairs[a])
            mask |= pairs[a]
        state[mask] = coefficient
    assert len(state) == 3003
    assert all(mask.bit_count() == 21 for mask in state)
    assert all(tuple(sum(WEIGHTS[i][axis] for i in range(32) if mask >> i & 1)
                     for axis in range(5)) == (1, 1, 1, 1, 1) for mask in state)
    assert all(not source_step(state, root, True) for root in range(5))
    payload = bytearray(b"P06PSGH1" + struct.pack("<I", len(state)))
    for mask, coefficient in sorted(state.items()):
        payload.extend(struct.pack("<Iq", mask, coefficient))
    path = OUT / "actual-image-psi-q2-theta21-spinor-highest.bin"
    path.write_bytes(payload)
    report = {
        "schema": "p06-psi-q2-theta21-spinor-highest-v1",
        "source": "e0 wedge L^10/10!",
        "grading": "theta21 minus twice q2 = 17",
        "field_to_d_reversal_sign": 1,
        "source_support": len(state),
        "source_max_abs": max(map(abs, state.values())),
        "highest_raising_checks": 5,
        "source_weight_doubled": [1, 1, 1, 1, 1],
        "payload_sha256": hashlib.sha256(payload).hexdigest(),
        "scope": "One theta21 spinor highest seed only. No normalized q2 Clebsch map, source membership or Fhat image.",
    }
    (OUT / "actual-image-psi-q2-theta21-spinor-highest.json").write_text(
        json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": True, "support": len(state),
                      "payload_sha256": report["payload_sha256"]}))


if __name__ == "__main__":
    main()
