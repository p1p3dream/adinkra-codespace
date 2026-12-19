#!/usr/bin/env python3
"""Typed six-column Lefschetz calibration for the grade18 regular G4 family."""
from __future__ import annotations

import hashlib
import json
import struct
from math import factorial
from pathlib import Path

import numpy as np

from p06_grade20_q1_longitudinal_source import GAMMA, OUT, ROOT, lefschetz, reverse32, sign, theta_sign


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def pair_source(matrix: np.ndarray) -> dict[int, int]:
    assert np.array_equal(matrix, -matrix.T)
    return {(1 << a) | (1 << b): int(matrix[a, b])
            for a in range(32) for b in range(a + 1, 32) if matrix[a, b]}


def lift(source: dict[int, int], power: int) -> dict[int, int]:
    out = source
    for _ in range(power):
        out = lefschetz(out)
    denom = factorial(power)
    assert out and all(value % denom == 0 for value in out.values())
    return {mask: value // denom for mask, value in out.items()}


def main() -> None:
    gb = GAMMA.read_bytes()
    assert gb[:8] == b"SQPGATE1"
    gamma = np.frombuffer(gb, dtype="<i2", count=11 * 32 * 32,
                          offset=72).astype(np.int64).reshape(11, 32, 32)
    charge = np.zeros((32, 32), dtype=np.int64)
    for a in range(32):
        charge[a, 31 - a] = sign(a)
    # Field parameter is A=z wedge B, B=v1 wedge v2 wedge v3, at p=z.
    # Raised v_i contributes 2 Gamma(w_i). These exact B/Z pairings fix
    # physical index variance, not the otherwise-free Hom-column scale.
    z3 = 8 * gamma[6] @ gamma[7] @ gamma[8] @ (-charge)
    z4 = 8 * gamma[0] @ gamma[6] @ gamma[7] @ gamma[8] @ (-charge)
    b3 = charge @ gamma[1] @ gamma[2] @ gamma[3]
    b4 = charge @ gamma[0] @ gamma[1] @ gamma[2] @ gamma[3]
    assert sum(int(b3[a, b] * z3[a, b]) for a in range(32) for b in range(a + 1, 32)) == 16
    assert sum(int(b4[a, b] * z4[a, b]) for a in range(32) for b in range(a + 1, 32)) == -16
    base3, base4 = pair_source(z3), pair_source(z4)
    assert len(base3) == len(base4) == 2

    definitions = [
        ("q1-theta20-00100", 1, 20, 5, "Z3(i_p A)"),
        ("q2-theta22-00010", 2, 22, 4, "Z4(p wedge i_p A)"),
        ("q3-theta24-00100", 3, 24, 3, "s Z3(i_p A)"),
        ("q4-theta26-00010", 4, 26, 2, "s Z4(p wedge i_p A)"),
        ("q5-theta28-00100", 5, 28, 1, "s^2 Z3(i_p A)"),
        ("q6-theta30-00010", 6, 30, 0, "s^2 Z4(p wedge i_p A)"),
    ]
    entries = []
    for name, q, theta_degree, power, formula in definitions:
        formal_degree = 32 - theta_degree
        formal = lift(base3 if "00100" in name else base4, power)
        assert all(mask.bit_count() == formal_degree for mask in formal)
        theta = {reverse32(mask): value * theta_sign(reverse32(mask), formal_degree)
                 for mask, value in formal.items()}
        assert len(theta) == len(formal)
        assert all(theta[reverse32(mask)] * theta_sign(reverse32(mask), formal_degree) == value
                   for mask, value in formal.items())
        path = OUT / f"actual-image-curvature-fourform-grade18-{name}-longitudinal.bin"
        path.write_bytes(b"P06PSGH1" + struct.pack("<I", len(theta)) +
                         b"".join(struct.pack("<Iq", mask, coefficient)
                                  for mask, coefficient in sorted(theta.items())))
        entries.append({"name": name, "q": q, "theta_degree": theta_degree,
                        "formal_degree": formal_degree, "grade": theta_degree - 2 * q,
                        "formula": formula, "terms": len(theta),
                        "max_abs": max(map(abs, theta.values())),
                        "payload": str(path.relative_to(ROOT)), "payload_sha256": sha(path),
                        "formal_first": list(min(formal.items())),
                        "theta_first": list(min(theta.items()))})
    assert len(entries) == 6 and all(e["grade"] == 18 for e in entries)
    receipt = {
        "schema": "p06-grade18-regular-g4-manifest-v1", "passed": True,
        "complete_g18": False,
        "longitudinal_field_input": "p=z, A=z wedge v1 wedge v2 wedge v3, i_p A=v1 wedge v2 wedge v3, s=1",
        "common_null_parameter_for_selector": "A'=w1 wedge B, B=v2 wedge v3 wedge v4; P_G A'=p wedge B/2",
        "regression_guard": "A=p wedge B has P_G A=s A and cannot replace A' in null selector tests",
        "pairing_B3Z3": 16, "pairing_B4Z4": -16,
        "available_geometric_columns": entries,
        "pending_hook_columns": [
            {"name": "q3-theta24-20100", "q": 3, "theta_degree": 24},
            {"name": "q4-theta26-20010", "q": 4, "theta_degree": 26},
        ],
        "complete_regular_descendant_count": 8,
        "gamma_sha256": sha(GAMMA),
        "scope": "Six exactly typed longitudinal sources for C_sigma calibration. No complete g18 rank, selector, or generic-null claim.",
    }
    report = OUT / "actual-image-curvature-fourform-grade18-regular-manifest.json"
    report.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(report))


if __name__ == "__main__":
    main()
