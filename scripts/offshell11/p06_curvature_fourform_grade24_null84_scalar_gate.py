#!/usr/bin/env python3
"""Null-DVR scalar-line and physical84 right-factor screen for grade24 A330."""
from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path

import numpy as np

from p06_curvature_fourform_typed_unit_gate import exterior_wedge, project, first_nonzero
from p06_curvature_fourform_theta28_scalar_gate import BETA, GAMMA, ROOT, OUT, sign

FULL = OUT / "actual-image-curvature-fourform-grade24-full-hom-positive.json"
JOIN = ROOT / "results/constrained_construction_fock256_join_v1/normal.json.bin"
SCALAR = ROOT / "results/constrained_construction_scalar14_image_generator_v1/normal.json"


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


def support(matrix: np.ndarray) -> dict[int, int]:
    assert np.array_equal(matrix, -matrix.T)
    return {(1 << a) | (1 << b): int(matrix[a, b])
            for a in range(32) for b in range(a + 1, 32) if matrix[a, b]}


def scale(source: dict[int, int], factor: int) -> dict[int, int]:
    return {mask: factor * value for mask, value in source.items() if factor * value}


def add(*sources: dict[int, int]) -> dict[int, int]:
    result = {}
    for source in sources:
        for mask, value in source.items():
            result[mask] = result.get(mask, 0) + value
    return {mask: value for mask, value in result.items() if value}


def physical(J: np.ndarray, row: list[list[int]]) -> list[tuple[int, int]]:
    result = []
    for i in range(256):
        real = imag = 0
        for j in range(256):
            x, y = map(int, J[i, j])
            u, v = row[j ^ 255]
            factor = -1 if (j & 170).bit_count() & 1 else 1
            real += factor * (x * u - y * v)
            imag += factor * (x * v + y * u)
        result.append((real, imag))
    return result


full = json.loads(FULL.read_text())
assert full["passed"] and full["unique_primitive_constrained_coefficients"] == [-3, -10, -2, 26, 0, 154]

# Correct physical upper-index four- and three-form gamma sources at
# p(s)=v1+s w1, A(s)=p(s) wedge v2 wedge v3 wedge v4, p(s)^2=s.
gb = GAMMA.read_bytes()
assert gb[:8] == b"SQPGATE1"
gamma = np.frombuffer(gb, dtype="<i2", count=11 * 32 * 32, offset=72).astype(np.int64).reshape(11, 32, 32)
C = np.zeros((32, 32), dtype=np.int64)
for a in range(32):
    C[a, 31 - a] = sign(a)


def product(indices):
    result = np.eye(32, dtype=np.int64)
    for index in indices:
        result = result @ gamma[index]
    return result


z_v = support(16 * product((6, 7, 8, 9)) @ (-C))
z_w = support(16 * product((1, 7, 8, 9)) @ (-C))
z_b = support(8 * product((7, 8, 9)) @ (-C))
assert z_v == {(1 << 30) | (1 << 31): -16}
assert z_w == {(1 << 14) | (1 << 15): -16}
assert len(z_b) == 2

q0_v = lefschetz(lefschetz(lefschetz(z_v, 1), 2), 3)
q0_w = lefschetz(lefschetz(lefschetz(z_w, 1), 2), 3)
q1_b = lefschetz(lefschetz(z_b, 1), 2)
q2_v = lefschetz(z_v, 1)
q2_w = lefschetz(z_w, 1)
source_jets = (
    scale(q0_v, -3),
    add(scale(q0_w, -3), scale(q1_b, -10), scale(q2_v, 24)),
    add(scale(q2_w, 24), scale(z_b, 154)),
)
assert [len(state) for state in source_jets] == [364, 560, 16]
assert [sorted(set((mask & 65535).bit_count() for mask in state)) for state in source_jets] == [[3], [1, 3, 5], [1, 3]]

bb = BETA.read_bytes()
assert bb[:8] == b"W22UNIT1" and len(bb) == 2333024
offset = 8 + 312
radicals = np.frombuffer(bb, dtype="<u4", count=560, offset=offset).tolist()
offset += 560 * 4
beta = np.frombuffer(bb, dtype="<i8", count=143360 * 2, offset=offset).reshape(143360, 2)
rid = {mask: index for index, mask in enumerate(radicals)}
beta_row, checks, hits = project(source_jets[0], beta, rid)
assert first_nonzero(beta_row) == [86, -1152, 0]
beta_support = [(i, a, b) for i, (a, b) in enumerate(beta_row) if a or b]
assert len(beta_support) == 8

# Reproduce the archived complete beta->physical-right-factor adapter before
# applying it to the new source. The adapter is not ordinary J times beta:
# it includes the complement j^255 and cf(j) orientation phase.
jb = JOIN.read_bytes()
assert jb[:8] == b"FK256J01"
J = np.frombuffer(jb, dtype="<i8", count=65536 * 2, offset=16560).reshape(256, 256, 2)
archived_row_offset = 8 + 312 + 560 * 4 + 143360 * 16 + 1760 * 16
archived_row = np.frombuffer(bb, dtype="<i8", count=512, offset=archived_row_offset).reshape(256, 2).tolist()
archived_physical = np.frombuffer(bb, dtype="<i8", count=512, offset=archived_row_offset + 4096).reshape(256, 2).tolist()
assert [list(value) for value in physical(J, archived_row)] == archived_physical
right_factor = physical(J, beta_row)
right_support = [(i, a, b) for i, (a, b) in enumerate(right_factor) if a or b]
assert right_support == [(48, 0, 18432), (95, 0, 18432), (118, 0, 18432)]
assert not any(a or b for a, b in right_factor[:44])
assert not any(a or b for a, b in right_factor[128:])

scalar = json.loads(SCALAR.read_text())
assert scalar["passed"] and scalar["valuation"] == 3
assert sorted(item["degree"] for item in scalar["degree_projections"]) == [3, 5, 7, 9, 11, 13]
assert [8 + (degree - 13) // 2 for degree in (3, 5)] == [3, 4]

receipt = {
    "schema": "p06-curvature-fourform-grade24-null84-scalar-gate-v1",
    "passed": True,
    "physical_null_family": "p(s)=v1+s w1, A(s)=p(s) wedge v2 wedge v3 wedge v4, p(s)^2=s",
    "source_jet_orders_0_to_2": [{"order": i, "terms": len(state),
                                  "radical_degrees": sorted(set((mask & 65535).bit_count() for mask in state))}
                                 for i, state in enumerate(source_jets)],
    "source_jet_formula": "-3 L³/3! Z4(A(s)) -10 s L²/2! Z3(B) +24 s L Z4(A(s)) +154 s² Z3(B), B=v2 wedge v3 wedge v4",
    "scalar_beta_first_nonzero": first_nonzero(beta_row),
    "scalar_beta_nonzero_entries": beta_support,
    "scalar_beta_word_checks": checks,
    "scalar_beta_hits": hits,
    "scalar_image_generator_valuation": scalar["valuation"],
    "scalar_source_degree_support": [3, 5, 7, 9, 11, 13],
    "leading_scalar_component": "At source order s^0 only q0 has radical degree3; its complete beta coefficient is a unit. The saved scalar source inventory has no N1 type, and the scalar image covector supports input degrees 3,5,7,9,11,13. For the N13 output, Fhat(s)_(13,l) has exponent 8+(l-13)/2: input N3 contributes s^3, N5 contributes s^4. Therefore s^1 times the N1,3,5 source jet cannot cancel the q0 s^3 scalar term: N1 has no scalar projection, s*N3 starts at s^4, and s*N5 at s^5. This type-1 scalar component has nonzero intrinsic class modulo s of that scalar image lattice.",
    "scalar_N13_input_exponents": {"N3": 3, "N5": 4, "N1": "absent scalar source type"},
    "archived_beta_to_right_factor_replay": True,
    "right_factor_formula": "P_i=sum_j cf(j) J[i,j] beta[j xor 255] with complex multiplication and cf(j)=(-1)^popcount(j&170)",
    "physical_right_factor_support": right_support,
    "physical_right_factor_bands_nonzero": {"44": 0, "84": 3, "odd128": 0},
    "scope": "This is a unit overlap with the intrinsic physical84 scalar Morita line, not a proof that the full image class lies in the superspin selector kernel. Other Morita types, radical/null-rotation actions on the whole class, old curvature relations, and off-shell closure remain untested.",
    "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in (FULL, BETA, JOIN, SCALAR, GAMMA)},
}
path = OUT / "actual-image-curvature-fourform-grade24-null84-scalar-gate.json"
path.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
print(sha(path))
