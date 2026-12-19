#!/usr/bin/env python3
"""Exact regular grade20 q1 source on the longitudinal 120 highest input."""
from __future__ import annotations

import hashlib
import json
import struct
from math import factorial
from pathlib import Path

import numpy as np

from p06_curvature_fourform_typed_unit_gate import exterior_wedge
from p06_curvature_fourform_theta28_scalar_gate import GAMMA, ROOT, OUT, sign


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def metric(a: int) -> int:
    return 1 if ((a & 21).bit_count() + a.bit_count()) & 1 else -1


def reverse32(mask: int) -> int:
    return int(f"{mask:032b}"[::-1], 2)


def theta_sign(theta: int, degree: int) -> int:
    result = -1 if (degree * (degree - 1) // 2) & 1 else 1
    for a in range(32):
        if theta & (1 << a):
            result *= metric(a if a < 16 else 31 - a)
    return result


def lefschetz(source: dict[int, int]) -> dict[int, int]:
    result: dict[int, int] = {}
    for a in range(16):
        pair = (1 << a) | (1 << (31 - a))
        for mask, value in source.items():
            s, out = exterior_wedge(pair, mask)
            if s:
                result[out] = result.get(out, 0) + sign(a) * s * value
    return {mask: value for mask, value in result.items() if value}


def main() -> None:
    gb = GAMMA.read_bytes()
    assert gb[:8] == b"SQPGATE1"
    gamma = np.frombuffer(gb, dtype="<i2", count=11 * 32 * 32, offset=72).astype(np.int64).reshape(11, 32, 32)
    c = np.zeros((32, 32), dtype=np.int64)
    for a in range(32):
        c[a, 31 - a] = sign(a)

    def product(indices: tuple[int, ...]) -> np.ndarray:
        result = np.eye(32, dtype=np.int64)
        for index in indices:
            result = result @ gamma[index]
        return result

    # p=z and A=z wedge v1 wedge v2 wedge v3, so i_p A=v1 wedge v2 wedge v3.
    # Raised physical v_i has Clifford representative 2 Gamma(w_i).
    lower = c @ product((1, 2, 3))
    upper = 8 * product((6, 7, 8)) @ (-c)
    assert np.array_equal(lower, -lower.T) and np.array_equal(upper, -upper.T)
    pairing = sum(int(lower[a, b]) * int(upper[a, b]) for a in range(32) for b in range(a + 1, 32))
    assert pairing == 16
    source = {(1 << a) | (1 << b): int(upper[a, b])
              for a in range(32) for b in range(a + 1, 32) if upper[a, b]}
    assert len(source) == 2
    for _ in range(4):
        source = lefschetz(source)
    assert source and all(mask.bit_count() == 10 and value % factorial(4) == 0 for mask, value in source.items())
    source = {mask: value // factorial(4) for mask, value in source.items()}
    assert len(source) == 2002 and max(map(abs, source.values())) == 8
    theta = {reverse32(mask): value * theta_sign(reverse32(mask), 10) for mask, value in source.items()}
    assert len(theta) == len(source)
    assert all(theta[reverse32(mask)] * theta_sign(reverse32(mask), 10) == value for mask, value in source.items())
    path = OUT / "actual-image-curvature-fourform-grade20-q1-theta22-longitudinal.bin"
    path.write_bytes(b"P06PSGH1" + struct.pack("<I", len(theta)) +
                     b"".join(struct.pack("<Iq", mask, value) for mask, value in sorted(theta.items())))
    receipt = {
        "schema": "p06-grade20-fourform-q1-longitudinal-source-v1",
        "passed": True,
        "field_input": "p=z, A=z wedge v1 wedge v2 wedge v3; i_p A=v1 wedge v2 wedge v3",
        "map": "(L^4/4!) wedge Z3(i_p A)",
        "regular_relation": "i_p P_G=(p^2)i_p, so this q1 map annihilates ker P_G=ker i_p over the polynomial domain",
        "B3Z3": pairing,
        "formal_degree": 10,
        "theta_degree": 22,
        "momentum_degree": 1,
        "graded_degree": 20,
        "terms": len(theta),
        "max_abs": max(map(abs, theta.values())),
        "payload_sha256": sha(path),
        "gamma_sha256": sha(GAMMA),
        "scope": "Exact typed longitudinal highest source export and theta-to-formal roundtrip. No C_sigma membership or physical selector result.",
    }
    report = OUT / "actual-image-curvature-fourform-grade20-q1-longitudinal-source.json"
    report.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(report))


if __name__ == "__main__":
    main()
