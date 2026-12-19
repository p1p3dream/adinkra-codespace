#!/usr/bin/env python3
"""Exact grade22 q1 theta24 longitudinal source through i_p A."""
from __future__ import annotations

import json
import struct

import numpy as np

from p06_grade20_q1_longitudinal_source import GAMMA, ROOT, OUT, sign, sha, lefschetz, reverse32, theta_sign


def main() -> None:
    gb = GAMMA.read_bytes()
    assert gb[:8] == b"SQPGATE1"
    gamma = np.frombuffer(gb, dtype="<i2", count=11 * 32 * 32, offset=72).astype(np.int64).reshape(11, 32, 32)
    c = np.zeros((32, 32), dtype=np.int64)
    for a in range(32):
        c[a, 31 - a] = sign(a)
    matrix = 8 * gamma[6] @ gamma[7] @ gamma[8] @ (-c)
    assert np.array_equal(matrix, -matrix.T)
    source = {(1 << a) | (1 << b): int(matrix[a, b])
              for a in range(32) for b in range(a + 1, 32) if matrix[a, b]}
    assert len(source) == 2
    for order in range(1, 4):
        source = lefschetz(source)
        assert all(value % order == 0 for value in source.values())
        source = {mask: value // order for mask, value in source.items()}
    assert source and all(mask.bit_count() == 8 for mask in source)
    theta = {reverse32(mask): value * theta_sign(reverse32(mask), 8) for mask, value in source.items()}
    assert all(theta[reverse32(mask)] * theta_sign(reverse32(mask), 8) == value for mask, value in source.items())
    path = OUT / "actual-image-curvature-fourform-grade22-q1-theta24-longitudinal.bin"
    path.write_bytes(b"P06PSGH1" + struct.pack("<I", len(theta)) +
                     b"".join(struct.pack("<Iq", mask, value) for mask, value in sorted(theta.items())))
    receipt = {
        "schema": "p06-grade22-fourform-q1-longitudinal-source-v1",
        "passed": True,
        "field_input": "p=z, A=z wedge v1 wedge v2 wedge v3, i_p A=v1 wedge v2 wedge v3",
        "source": "(L^3/3!) wedge Z3(i_p A)",
        "regular_relation": "ker P_G=ker i_p over the polynomial/DVR source, so this map descends",
        "theta_degree": 24, "formal_degree": 8, "momentum_degree": 1, "graded_degree": 22,
        "terms": len(theta), "max_abs": max(map(abs, theta.values())),
        "payload_sha256": sha(path), "gamma_sha256": sha(GAMMA),
        "scope": "Exact source export only, with free Hom scale. C_sigma, Fhat, selector and full grade22 completeness remain untested.",
    }
    report = OUT / "actual-image-curvature-fourform-grade22-q1-longitudinal-source.json"
    report.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(report))


if __name__ == "__main__":
    main()
