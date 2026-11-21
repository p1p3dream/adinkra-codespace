#!/usr/bin/env python3
"""Exact q0 and q2 four-form sources for the grade24 transverse210 screen."""
from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path

from p06_curvature_fourform_typed_unit_gate import exterior_wedge
from p06_curvature_fourform_theta28_scalar_gate import ROOT, OUT, sign


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def lefschetz(source: dict[int, int], divisor: int) -> dict[int, int]:
    result = {}
    for a in range(16):
        pair = (1 << a) | (1 << (31 - a))
        for mask, value in source.items():
            wedge_sign, output = exterior_wedge(pair, mask)
            if wedge_sign:
                result[output] = result.get(output, 0) + sign(a) * wedge_sign * value
    assert all(value % divisor == 0 for value in result.values())
    return {mask: value // divisor for mask, value in result.items() if value}


def metric(a: int) -> int:
    return 1 if ((a & 21).bit_count() + a.bit_count()) & 1 else -1


def theta_map(source: dict[int, int]) -> dict[int, int]:
    result = {}
    for formal, value in source.items():
        theta = int(f"{formal:032b}"[::-1], 2)
        degree = formal.bit_count()
        factor = -1 if (degree * (degree - 1) // 2) & 1 else 1
        for a in range(32):
            if theta & (1 << a):
                factor *= metric(a if a < 16 else 31 - a)
        result[theta] = value * factor
    return result


z4 = {(1 << 30) | (1 << 31): -16}
q2 = lefschetz(z4, 1)
q0 = lefschetz(lefschetz(q2, 2), 3)
assert len(q2) == 14 and len(q0) == 364
assert all(mask.bit_count() == 4 for mask in q2)
assert all(mask.bit_count() == 8 for mask in q0)

outputs = {}
for name, source in (("q0-theta24", q0), ("q2-theta28-00010", q2)):
    values = theta_map(source)
    path = OUT / f"actual-image-curvature-fourform-grade24-{name}.bin"
    path.write_bytes(b"P06PSGH1" + struct.pack("<I", len(values)) +
                     b"".join(struct.pack("<Iq", mask, value) for mask, value in sorted(values.items())))
    outputs[name] = {"path": str(path.relative_to(ROOT)), "sha256": sha(path),
                     "terms": len(values), "max_abs": max(abs(value) for value in values.values())}

receipt = {
    "schema": "p06-curvature-fourform-grade24-transverse-sources-v1",
    "passed": True,
    "input": "p=z, p²=1, A=v1 wedge v2 wedge v3 wedge v4, i_p A=0",
    "B4Z4": -16,
    "source_formulas": {"q0-theta24": "(L^3/3!) wedge Z4(A)",
                        "q2-theta28-00010": "L wedge p² Z4(A)"},
    "outputs": outputs,
    "scope": "Two exact transverse210 source columns. The q2 theta28 10002 column is in a separate source receipt. No constraint or image result.",
}
path = OUT / "actual-image-curvature-fourform-grade24-transverse-sources.json"
path.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
print(sha(path))
