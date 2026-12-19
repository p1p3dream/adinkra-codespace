#!/usr/bin/env python3
"""Typed q1 theta30 source for the sole grade28 regular-G4 channel."""
from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path

import numpy as np

from p06_grade20_q1_longitudinal_source import GAMMA, OUT, ROOT, sign, reverse32, theta_sign

SOURCE = OUT / "actual-image-curvature-fourform-grade28-q1-theta30-longitudinal.bin"
RECEIPT = OUT / "actual-image-curvature-fourform-grade28-q1-longitudinal-source.json"
KOSZUL = OUT / "actual-image-curvature-fourform-koszul-finite-presentation.json"
G28 = OUT / "actual-image-curvature-fourform-grade28-hom-no-go.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    assert json.loads(KOSZUL.read_text())["passed"]
    grade28 = json.loads(G28.read_text())
    assert grade28["passed"] and grade28["hom_channels"][1]["target"] == "00100"
    raw = GAMMA.read_bytes()
    gamma = np.frombuffer(raw, dtype="<i2", count=11 * 32 * 32,
                          offset=72).astype(np.int64).reshape(11, 32, 32)
    charge = np.zeros((32, 32), dtype=np.int64)
    for a in range(32):
        charge[a, 31 - a] = sign(a)
    z3 = 8 * gamma[6] @ gamma[7] @ gamma[8] @ (-charge)
    assert np.array_equal(z3, -z3.T)
    formal = {(1 << a) | (1 << b): int(z3[a, b])
              for a in range(32) for b in range(a + 1, 32) if z3[a, b]}
    assert len(formal) == 2 and all(mask.bit_count() == 2 for mask in formal)
    theta = {reverse32(mask): value * theta_sign(reverse32(mask), 30)
             for mask, value in formal.items()}
    # P06PSGH1 carries the Hodge-complemented theta labels: bitcount is
    # the formal source degree 32-30=2. CUDA theta_map reverses them back.
    assert len(theta) == 2 and all(mask.bit_count() == 2 for mask in theta)
    SOURCE.write_bytes(b"P06PSGH1" + struct.pack("<I", len(theta)) +
                       b"".join(struct.pack("<Iq", mask, coefficient)
                                for mask, coefficient in sorted(theta.items())))
    receipt = {
        "schema": "p06-grade28-fourform-q1-longitudinal-source-v1",
        "passed": True,
        "field_input": "p=z, A=z wedge v1 wedge v2 wedge v3, i_p A=v1 wedge v2 wedge v3",
        "source": "Z3(i_p A), unique q1 theta30 00100 regular-descending channel",
        "theta_degree": 30, "formal_degree": 2, "momentum_degree": 1,
        "graded_degree": 28, "terms": 2,
        "payload_label_convention": "Hodge-complemented theta labels, bitcount2; CUDA theta_map restores formal degree2",
        "formal_records": [[mask, coefficient] for mask, coefficient in sorted(formal.items())],
        "payload_sha256": sha(SOURCE),
        "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in (GAMMA, KOSZUL, G28)},
        "scope": "Typed source only. C_sigma, Fhat, and selector are untested.",
    }
    RECEIPT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(RECEIPT))


if __name__ == "__main__":
    main()
