#!/usr/bin/env python3
"""Correct-grade theta19 spinor source on the psi gauge highest vector."""

from __future__ import annotations

import hashlib
import itertools
import json
import struct
from pathlib import Path

from p06_psi_gamma_traceless_highest import source_step, WEIGHTS


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "docs/11d-offshell-work/P06"
INVENTORY = OUT / "actual-image-psi-q1-hom-inventory.json"


def wedge_sign(left: int, right: int) -> int:
    if left & right:
        raise AssertionError("overlapping wedge")
    inversions = sum((right & ((1 << bit) - 1)).bit_count()
                     for bit in range(32) if left >> bit & 1)
    return -1 if inversions & 1 else 1


def main():
    inventory = json.loads(INVENTORY.read_text())
    if inventory["theta19_multiplicities"]["00001"] != 1 or inventory["gauge_active_symmetric_columns"] != 1:
        raise AssertionError("correct q1 inventory drift")
    pairs = [(1 << a) | (1 << (31 - a)) for a in range(16)]
    signs = [(-1 if (a & 21).bit_count() & 1 else 1) for a in range(16)]
    state = {}
    for subset in itertools.combinations(range(1, 16), 9):
        mask, coefficient = 1, 1
        for a in subset:
            coefficient *= signs[a] * wedge_sign(mask, pairs[a])
            mask |= pairs[a]
        state[mask] = coefficient
    if len(state) != 5005 or any(mask.bit_count() != 19 for mask in state):
        raise AssertionError("theta19 L9 spinor support")
    if any(source_step(state, root, True) for root in range(5)):
        raise AssertionError("theta19 spinor highest property")
    target_weight = (1, 1, 1, 1, 1)
    if any(tuple(sum(WEIGHTS[i][axis] for i in range(32) if mask >> i & 1)
                 for axis in range(5)) != target_weight for mask in state):
        raise AssertionError("theta19 source weight")
    # The symmetric p tensor p tensor epsilon input has nonzero spinor
    # projection: z² tensor e0 = S/11 + 4G/143 + 4H/13.
    payload = bytearray(b"P06PSGH1" + struct.pack("<I", len(state)))
    for mask, coefficient in sorted(state.items()):
        payload.extend(struct.pack("<Iq", mask, coefficient))
    OUT.mkdir(parents=True, exist_ok=True)
    path = OUT / "actual-image-psi-q1-theta19-gauge-highest.bin"
    path.write_bytes(payload)
    report = {
        "schema": "p06-psi-q1-theta19-gauge-highest-v1",
        "grading": "theta degree 19 minus 2 times one momentum = 17",
        "source": "e0 wedge L^9/9!",
        "source_support": len(state),
        "source_max_abs": max(map(abs, state.values())),
        "highest_raising_checks": 5,
        "complete_gauge_active_q1_multiplicity": 1,
        "abstract_gauge_spinor_projection": "z tensor z tensor e0 has S coefficient 1/11",
        "payload_sha256": hashlib.sha256(payload).hexdigest(),
        "scope": "One correctly graded q1 source on the first Spin10 gauge chirality. No Fhat/M/N Ward, other chirality, or full psi map.",
    }
    (OUT / "actual-image-psi-q1-theta19-gauge-highest.json").write_text(
        json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": True, "support": len(state),
                      "payload_sha256": report["payload_sha256"]}))


if __name__ == "__main__":
    main()
