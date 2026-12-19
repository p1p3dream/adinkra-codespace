#!/usr/bin/env python3
"""Independent decode, rank, and highest-seed checks for first A3 source copy."""

import hashlib
import json
import struct
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "docs/11d-offshell-work/P06"


def decode(path, magic):
    data = path.read_bytes()
    assert data[:len(magic)] == magic
    count = struct.unpack_from("<I", data, len(magic))[0]
    assert count == 165
    pos = len(magic) + 4
    columns = []
    for _ in range(count):
        nnz, denominator = struct.unpack_from("<Iq", data, pos)
        pos += 12
        assert denominator > 0
        column = {}
        for _ in range(nnz):
            mask, numerator = struct.unpack_from("<Iq", data, pos)
            pos += 12
            assert mask not in column and numerator
            column[mask] = Fraction(numerator, denominator)
        columns.append(column)
    assert pos == len(data)
    return data, columns


def rank_mod(columns, prime):
    pivots = {}
    for col in columns:
        vec = {row: (v.numerator * pow(v.denominator, -1, prime)) % prime for row, v in col.items()}
        vec = {r: v for r, v in vec.items() if v}
        while vec:
            row = min(vec)
            if row not in pivots:
                inverse = pow(vec[row], -1, prime)
                pivots[row] = {r: v * inverse % prime for r, v in vec.items()}
                break
            coefficient = vec[row]
            for r, v in pivots[row].items():
                new = (vec.get(r, 0) - coefficient * v) % prime
                if new:
                    vec[r] = new
                else:
                    vec.pop(r, None)
    return len(pivots)


data2, J2 = decode(OUT / "actual-image-a3-theta2-full.bin", b"P06A3TH2")
data16, J16 = decode(OUT / "actual-image-a3-theta16-full.bin", b"P06A3T16")
highest = (OUT / "actual-image-a3-theta16-highest.bin").read_bytes()
assert highest[:8] == b"P06A3H16"
count = struct.unpack_from("<I", highest, 8)[0]
assert len(highest) == 12 + 12 * count
independent = dict(struct.unpack_from("<Iq", highest, 12 + 12 * k) for k in range(count))
assert J16[0] == independent
assert J2[0] == {6: -1, 9: 1}
assert all(len(col) and all(m.bit_count() == 16 for m in col) for col in J16)
ranks = {str(prime): rank_mod(J2, prime) for prime in (65521, 65519)}
assert list(ranks.values()) == [165, 165]
report = {
    "schema": "p06-a3-first-full-export-independent-audit-v1",
    "theta2_column_count": len(J2),
    "theta16_column_count": len(J16),
    "theta2_modular_ranks": ranks,
    "theta16_highest_matches_independent_divided_power": True,
    "theta16_nonzero_columns": sum(bool(v) for v in J16),
    "theta2_payload_sha256": hashlib.sha256(data2).hexdigest(),
    "theta16_payload_sha256": hashlib.sha256(data16).hexdigest(),
    "theta16_rank_argument": "A nonzero Lorentz intertwiner from irreducible Lambda^3 V has zero kernel, hence rank 165 over Q; the producer checks all simple raising and lowering equations.",
}
(OUT / "actual-image-a3-theta16-full-audit.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
print(json.dumps(report, indent=2, sort_keys=True))
