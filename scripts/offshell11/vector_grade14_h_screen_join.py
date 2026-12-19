#!/usr/bin/env python3
"""Exact physical Spin(9) screen join for the grade-14 vector source."""

from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
CAN = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
PHYS = ROOT / "results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin"
JOIN = ROOT / "results/constrained_construction_fock256_join_v1/normal.json.bin"
OUT = ROOT / "results/direct_splitting_grade14_h_screen_join_20261031/receipt.json"
SHA = {
    "canonical": "330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b",
    "physical": "9e93baf58e60ccd9b4e2be2eab2ca722a03c770dfabacb6619056ae901ce2044",
    "join": "07f9205cd5c80c85d8e1955e968f0e14715d41a747cb523487857d81e3893780",
}
N = 32


def zadd(a: tuple[int, int], b: tuple[int, int]) -> tuple[int, int]:
    return a[0] + b[0], a[1] + b[1]


def zmul(a: tuple[int, int], b: tuple[int, int]) -> tuple[int, int]:
    return a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]


def matmul(a: list[list[tuple[int, int]]],
           b: list[list[tuple[int, int]]]) -> list[list[tuple[int, int]]]:
    return [[(sum(a[i][k][0] * b[k][j][0] - a[i][k][1] * b[k][j][1]
                  for k in range(N)),
              sum(a[i][k][0] * b[k][j][1] + a[i][k][1] * b[k][j][0]
                  for k in range(N))) for j in range(N)] for i in range(N)]


def main() -> None:
    for name, path in (("canonical", CAN), ("physical", PHYS), ("join", JOIN)):
        if hashlib.sha256(path.read_bytes()).hexdigest() != SHA[name]:
            raise AssertionError(f"{name} payload drift")
    can, phys, join = CAN.read_bytes(), PHYS.read_bytes(), JOIN.read_bytes()
    if (can[:8], phys[:8], join[:8]) != (b"SQPGATE1", b"H1760MJ1", b"FK256J01"):
        raise AssertionError("input magic")
    gflat = struct.unpack_from("<11264h", can, 72)
    hflat = struct.unpack_from("<11264b", phys, 16392)
    sflat = struct.unpack_from("<2048i", phys, 8)
    rflat = struct.unpack_from("<2048q", join, 8 + 168)
    g = [[[(gflat[1024 * v + 32 * i + j], 0) for j in range(N)] for i in range(N)]
         for v in range(11)]
    h = [[[(hflat[1024 * v + 32 * i + j], 0) for j in range(N)] for i in range(N)]
         for v in range(11)]
    raw_s = [[(sflat[2 * (32 * i + j)], sflat[2 * (32 * i + j) + 1]) for j in range(N)]
             for i in range(N)]
    r = [[(rflat[2 * (32 * i + j)], rflat[2 * (32 * i + j) + 1]) for j in range(N)]
         for i in range(N)]
    u = [[(g[1][i][j][0] - g[6][i][j][0], 0) for j in range(N)] for i in range(N)]
    s = matmul(u, raw_s)
    sr = matmul(s, r)
    if any(sr[i][j] != (2 if i == j else 0, 0) for i in range(N) for j in range(N)):
        raise AssertionError("physical-canonical spinor inverse")

    # H2..H9 are four real/imaginary screen pairs, H10 is the z-reflected axis.
    # Entries are coefficient pairs (real, imaginary) on SQ physical vectors.
    relation = []
    for pair in range(4):
        v, w = pair + 2, pair + 7
        relation.append({v: (-1, 0), w: (-1, 0)})
        relation.append({v: (0, 1), w: (0, -1)})
    relation.append({0: (-1, 0)})
    entry_checks = 0
    max_abs = 0
    for offset, terms in enumerate(relation):
        actual = matmul(matmul(s, h[2 + offset]), r)
        for i in range(N):
            for j in range(N):
                expected = (0, 0)
                for v, coefficient in terms.items():
                    expected = zadd(expected, zmul(coefficient, g[v][i][j]))
                expected = (2 * expected[0], 2 * expected[1])
                if actual[i][j] != expected:
                    raise AssertionError(f"screen gamma join H{2+offset} row={i} col={j}")
                max_abs = max(max_abs, abs(actual[i][j][0]), abs(actual[i][j][1]))
                entry_checks += 1
    if entry_checks != 9216:
        raise AssertionError("coverage")
    report = {
        "schema": "direct-splitting-grade14-H-screen-join-v1",
        "passed": True,
        "inputs_sha256": SHA,
        "physical_axes": list(range(2, 11)),
        "canonical_order": ["z", "v1", "v2", "v3", "v4", "v5", "w1", "w2", "w3", "w4", "w5"],
        "physical_to_canonical_screen": [
            {str(v): [re, im] for v, (re, im) in terms.items()} for terms in relation
        ],
        "spinor_inverse_entry_checks": 1024,
        "screen_gamma_entry_checks": entry_checks,
        "maximum_abs_join_numerator": max_abs,
        "basis_relation": "S R=2I and S Gamma_H_a R=2 sum_v T[a,v] Gamma_SQ_v, with S=(Gamma_v1-Gamma_w1)Sraw",
        "boundary": "Exact H1760 orthonormal Spin(9) screen to SQ null vector and spinor basis join. No scalar image contraction or irreducibility claim.",
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": True, "receipt": str(OUT.relative_to(ROOT)),
                      "entry_checks": entry_checks}))


if __name__ == "__main__":
    main()
