#!/usr/bin/env python3
"""Independent beta/right-factor and scalar valuation audit for grade-24 A330."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np

from p06_curvature_fourform_typed_unit_gate import exterior_wedge, project
from p06_curvature_fourform_theta28_scalar_gate import BETA, GAMMA, ROOT, OUT, sign


JOIN = ROOT / "results/constrained_construction_fock256_join_v1/normal.json.bin"
SCALAR = ROOT / "results/constrained_construction_scalar14_image_generator_v1/normal.json"
GATE = OUT / "actual-image-curvature-fourform-grade24-null84-scalar-gate.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def mul(x: tuple[int, int], y: tuple[int, int]) -> tuple[int, int]:
    return x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0]


def physical(j: np.ndarray, row: list[list[int]]) -> list[tuple[int, int]]:
    output = []
    for i in range(256):
        a = b = 0
        for k in range(256):
            coefficient = tuple(int(x) for x in j[i, k])
            v = mul(coefficient, tuple(row[k ^ 255]))
            phase = -1 if (k & 170).bit_count() & 1 else 1
            a += phase * v[0]
            b += phase * v[1]
        output.append((a, b))
    return output


def wedge_l(source: dict[int, int], divisor: int) -> dict[int, int]:
    target = {}
    for i in range(16):
        pair = (1 << i) | (1 << (31 - i))
        for mask, value in source.items():
            phase, output = exterior_wedge(pair, mask)
            if phase:
                target[output] = target.get(output, 0) + phase * sign(i) * value
    assert all(value % divisor == 0 for value in target.values())
    return {mask: value // divisor for mask, value in target.items() if value}


def main() -> None:
    gate = json.loads(GATE.read_text())
    assert gate["passed"]
    gamma_blob = GAMMA.read_bytes()
    assert gamma_blob[:8] == b"SQPGATE1"
    gamma = np.frombuffer(gamma_blob, dtype="<i2", count=11 * 32 * 32,
                          offset=72).astype(np.int64).reshape(11, 32, 32)
    charge = np.zeros((32, 32), dtype=np.int64)
    for i in range(32):
        charge[i, 31 - i] = sign(i)

    def zform(indices: tuple[int, ...], factor: int) -> dict[int, int]:
        matrix = np.eye(32, dtype=np.int64)
        for i in indices:
            matrix = matrix @ gamma[i]
        matrix = factor * matrix @ (-charge)
        assert np.array_equal(matrix, -matrix.T)
        return {(1 << a) | (1 << b): int(matrix[a, b])
                for a in range(32) for b in range(a + 1, 32) if matrix[a, b]}

    z_v = zform((6, 7, 8, 9), 16)
    z_w = zform((1, 7, 8, 9), 16)
    z_b = zform((7, 8, 9), 8)
    assert z_v == {(1 << 30) | (1 << 31): -16}
    assert z_w == {(1 << 14) | (1 << 15): -16}
    assert len(z_b) == 2
    q0_v = wedge_l(wedge_l(wedge_l(z_v, 1), 2), 3)
    q0_w = wedge_l(wedge_l(wedge_l(z_w, 1), 2), 3)
    q1_b = wedge_l(wedge_l(z_b, 1), 2)
    q2_v = wedge_l(z_v, 1)
    q2_w = wedge_l(z_w, 1)

    def combine(*items: tuple[int, dict[int, int]]) -> dict[int, int]:
        result = {}
        for factor, source in items:
            for mask, value in source.items():
                result[mask] = result.get(mask, 0) + factor * value
        return {mask: value for mask, value in result.items() if value}

    jets = [combine((-3, q0_v)),
            combine((-3, q0_w), (-10, q1_b), (24, q2_v)),
            combine((24, q2_w), (154, z_b))]
    assert [len(x) for x in jets] == [364, 560, 16]
    assert [sorted({(mask & 65535).bit_count() for mask in x}) for x in jets] == [
        [3], [1, 3, 5], [1, 3]]

    beta_blob = BETA.read_bytes()
    assert beta_blob[:8] == b"W22UNIT1"
    offset = 8 + 312
    radical_masks = np.frombuffer(beta_blob, dtype="<u4", count=560, offset=offset).tolist()
    offset += 560 * 4
    beta = np.frombuffer(beta_blob, dtype="<i8", count=143360 * 2,
                         offset=offset).reshape(143360, 2)
    row, checks, hits = project(jets[0], beta, {mask: i for i, mask in enumerate(radical_masks)})
    support = [(i, a, b) for i, (a, b) in enumerate(row) if a or b]
    assert [list(x) for x in support] == gate["scalar_beta_nonzero_entries"] and len(support) == 8
    assert checks == 93184 and hits == 30

    join_blob = JOIN.read_bytes()
    assert join_blob[:8] == b"FK256J01"
    j = np.frombuffer(join_blob, dtype="<i8", count=65536 * 2,
                      offset=16560).reshape(256, 256, 2)
    archived_offset = 8 + 312 + 560 * 4 + 143360 * 16 + 1760 * 16
    archived_row = np.frombuffer(beta_blob, dtype="<i8", count=512,
                                 offset=archived_offset).reshape(256, 2).tolist()
    archived_phys = np.frombuffer(beta_blob, dtype="<i8", count=512,
                                  offset=archived_offset + 4096).reshape(256, 2).tolist()
    assert physical(j, archived_row) == [tuple(x) for x in archived_phys]
    right = physical(j, row)
    right_support = [(i, a, b) for i, (a, b) in enumerate(right) if a or b]
    assert right_support == [(48, 0, 18432), (95, 0, 18432), (118, 0, 18432)]
    assert all(44 <= i < 128 for i, _, _ in right_support)
    scalar = json.loads(SCALAR.read_text())
    assert scalar["passed"] and scalar["valuation"] == 3
    assert sorted(item["degree"] for item in scalar["degree_projections"]) == [3, 5, 7, 9, 11, 13]
    for path, expected in gate["input_sha256"].items():
        assert sha(ROOT / path) == expected

    inputs = [GATE, BETA, GAMMA, JOIN, SCALAR]
    receipt = {
        "schema": "p06-curvature-fourform-grade24-null84-independent-audit-v1",
        "passed": True,
        "source_jet_radical_degrees": [[3], [1, 3, 5], [1, 3]],
        "beta_support_count": 8,
        "archived_right_factor_adapter_replayed_all_256": True,
        "right_factor_support": right_support,
        "intrinsic_scalar_component": "The s0 source has N3 and nonzero beta coefficient; the scalar image generator has ambient valuation3. Later jets have explicit s factors, while higher odd N enter at higher valuation, so the scalar component is primitive in its own image line.",
        "boundary": "This right-factor 84 alignment and one scalar-Morita unit do not show that the whole image class is the physical84 socle or lies in the superspin selector kernel. A full image-lattice and radical/null-rotation test remains necessary.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in inputs},
    }
    output = OUT / "actual-image-curvature-fourform-grade24-null84-independent-audit.json"
    output.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(output))


if __name__ == "__main__":
    main()
