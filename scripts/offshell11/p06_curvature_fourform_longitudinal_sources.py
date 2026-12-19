#!/usr/bin/env python3
"""Exact gamma and Lefschetz sources for the grade26 longitudinal120 gate."""
from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path

import numpy as np

from p06_curvature_fourform_typed_unit_gate import exterior_wedge
from p06_curvature_fourform_theta28_scalar_gate import GAMMA, ROOT, OUT, sign, sha


def metric(a: int) -> int:
    return 1 if ((a & 21).bit_count() + a.bit_count()) & 1 else -1


def reverse32(mask: int) -> int:
    return int(f"{mask:032b}"[::-1], 2)


def to_theta(source: dict[int, int]) -> dict[int, int]:
    result = {}
    for formal, value in source.items():
        theta = reverse32(formal)
        degree = formal.bit_count()
        factor = -1 if (degree * (degree - 1) // 2) & 1 else 1
        for a in range(32):
            if theta & (1 << a):
                factor *= metric(a if a < 16 else 31 - a)
        result[theta] = value * factor
    return result


def lefschetz(source: dict[int, int]) -> dict[int, int]:
    result = {}
    for a in range(16):
        pair = (1 << a) | (1 << (31 - a))
        for mask, value in source.items():
            s, out = exterior_wedge(pair, mask)
            if s:
                result[out] = result.get(out, 0) + sign(a) * s * value
    return {mask: value for mask, value in result.items() if value}


def write_payload(name: str, source: dict[int, int]) -> tuple[str, int]:
    values = to_theta(source)
    path = OUT / f"actual-image-curvature-fourform-longitudinal-{name}.bin"
    path.write_bytes(b"P06PSGH1" + struct.pack("<I", len(values)) +
                     b"".join(struct.pack("<Iq", mask, coeff) for mask, coeff in sorted(values.items())))
    return sha(path), len(values)


gb = GAMMA.read_bytes()
assert gb[:8] == b"SQPGATE1"
gamma = np.frombuffer(gb, dtype="<i2", count=11 * 32 * 32, offset=72).astype(np.int64).reshape(11, 32, 32)
c = np.zeros((32, 32), dtype=np.int64)
for a in range(32):
    c[a, 31 - a] = sign(a)


def product(indices: tuple[int, ...]) -> np.ndarray:
    value = np.eye(32, dtype=np.int64)
    for index in indices:
        value = value @ gamma[index]
    return value


# A=z wedge v1 wedge v2 wedge v3 and i_z A=v1 wedge v2 wedge v3.
# Each raised v_i contributes 2 Gamma(w_i); z is self-dual.
b4 = c @ product((0, 1, 2, 3))
z4 = 8 * product((0, 6, 7, 8)) @ (-c)
b3 = c @ product((1, 2, 3))
z3 = 8 * product((6, 7, 8)) @ (-c)
assert all(np.array_equal(m, -m.T) for m in (b4, z4, b3, z3))
dot4 = sum(int(b4[a, b]) * int(z4[a, b]) for a in range(32) for b in range(a + 1, 32))
dot3 = sum(int(b3[a, b]) * int(z3[a, b]) for a in range(32) for b in range(a + 1, 32))
assert dot4 == -16 and dot3 == 16


def support(matrix: np.ndarray) -> dict[int, int]:
    return {(1 << a) | (1 << b): int(matrix[a, b])
            for a in range(32) for b in range(a + 1, 32) if matrix[a, b]}


q2 = support(z4)
q1 = lefschetz(support(z3))
q0 = lefschetz(lefschetz(q2))
# L^2/2!, not L^2. Each unordered pair occurs twice in the double wedge.
assert all(value % 2 == 0 for value in q0.values())
q0 = {mask: value // 2 for mask, value in q0.items()}
assert all(mask.bit_count() == grade for source, grade in ((q0, 6), (q1, 4), (q2, 2)) for mask in source)
assert len(q2) == 2

outputs = {}
for name, source in (("q0-theta26", q0), ("q1-theta28", q1), ("q2-theta30", q2)):
    h, count = write_payload(name, source)
    outputs[name] = {"terms": count, "sha256": h, "max_abs": max(abs(x) for x in source.values())}

receipt = {
    "schema": "p06-curvature-fourform-longitudinal-sources-v1",
    "passed": True,
    "field_input": "p=z, A=z wedge v1 wedge v2 wedge v3; i_p A=v1 wedge v2 wedge v3; p^2=1",
    "B4Z4": dot4,
    "B3Z3": dot3,
    "q0_source": "(L^2/2) wedge Z4(A)",
    "q1_source": "L wedge Z3(i_p A)",
    "q2_source": "Z4(A), representing p^2 A at p=z; p wedge i_p A has the same value on this longitudinal input",
    "outputs": outputs,
    "scope": "Exact three source-column exports for the longitudinal Spin10 120 highest. The q1 map scale is free until the four-column Hom solve; the q2 two maps coincide on this input. No constraint or image result yet.",
    "input_sha256": {str(GAMMA.relative_to(ROOT)): sha(GAMMA)},
}
path = OUT / "actual-image-curvature-fourform-longitudinal-sources.json"
path.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
print(sha(path))
