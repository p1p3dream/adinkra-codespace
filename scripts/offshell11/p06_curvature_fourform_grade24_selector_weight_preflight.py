#!/usr/bin/env python3
"""Exact split-frame weight payload for the grade-24 physical four-form gate."""

from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path

import numpy as np

from p06_curvature_fourform_grade24_null84_independent_audit import (
    GAMMA, ROOT, OUT, sign, wedge_l,
)

GATE = OUT / "actual-image-curvature-fourform-grade24-restricted-curvature-gate.json"
RECEIPT = OUT / "actual-image-curvature-fourform-grade24-selector-weight-preflight.json"
PAYLOAD = OUT / "actual-image-curvature-fourform-grade24-selector-weight-preflight.bin"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def form_source(gamma: np.ndarray, charge: np.ndarray, indices: tuple[int, ...], scale: int) -> dict[int, int]:
    matrix = np.eye(32, dtype=np.int64)
    for index in indices:
        matrix = matrix @ gamma[index]
    matrix = scale * matrix @ (-charge)
    assert np.array_equal(matrix, -matrix.T)
    return {(1 << a) | (1 << b): int(matrix[a, b])
            for a in range(32) for b in range(a + 1, 32) if matrix[a, b]}


def combine(*items: tuple[int, dict[int, int]]) -> dict[int, int]:
    out: dict[int, int] = {}
    for coefficient, source in items:
        for mask, value in source.items():
            out[mask] = out.get(mask, 0) + coefficient * value
    return {mask: value for mask, value in out.items() if value}


def canonical_bytes(group: dict[int, int]) -> bytes:
    return b"".join(struct.pack("<Iq", mask, value) for mask, value in sorted(group.items()))


def main() -> None:
    gate = json.loads(GATE.read_text())
    assert gate["passed"] and gate["fixed_null_scalar_source"].endswith("[86,-576,0]")
    blob = GAMMA.read_bytes()
    assert blob[:8] == b"SQPGATE1"
    gamma = np.frombuffer(blob, dtype="<i2", count=11 * 32 * 32, offset=72).astype(np.int64).reshape(11, 32, 32)
    charge = np.zeros((32, 32), dtype=np.int64)
    for a in range(32):
        charge[a, 31 - a] = sign(a)
    zv = form_source(gamma, charge, (6, 7, 8, 9), 16)
    zw = form_source(gamma, charge, (1, 7, 8, 9), 16)
    zb = form_source(gamma, charge, (7, 8, 9), 8)
    assert zv == {(1 << 30) | (1 << 31): -16}
    assert zw == {(1 << 14) | (1 << 15): -16}
    assert len(zb) == 2
    l3v = wedge_l(wedge_l(wedge_l(zv, 1), 2), 3)
    l3w = wedge_l(wedge_l(wedge_l(zw, 1), 2), 3)
    l2b = wedge_l(wedge_l(zb, 1), 2)
    lv = wedge_l(zv, 1)
    lw = wedge_l(zw, 1)
    jets = [combine((-3, l3v)),
            combine((-3, l3w), (-10, l2b), (24, lv)),
            combine((24, lw), (154, zb))]
    assert [len(jet) for jet in jets] == [364, 560, 16]

    groups: dict[int, dict[int, int]] = {}
    contributions: dict[int, list[dict[str, int]]] = {}
    for j, jet in enumerate(jets):
        by_degree: dict[int, dict[int, int]] = {}
        for mask, value in jet.items():
            degree = (mask & 65535).bit_count()
            by_degree.setdefault(degree, {})[mask] = value
        for degree, state in sorted(by_degree.items()):
            h = 2 * j + degree
            groups[h] = combine((1, groups.get(h, {})), (1, state))
            contributions.setdefault(h, []).append({"source_s_order": j, "radical_degree": degree,
                                                      "terms": len(state)})
    assert sorted(groups) == [3, 5, 7]
    assert [[(x["source_s_order"], x["radical_degree"]) for x in contributions[h]]
            for h in (3, 5, 7)] == [[(0, 3), (1, 1)], [(1, 3), (2, 1)], [(1, 5), (2, 3)]]
    assert all((mask & 65535).bit_count() & 1 for group in groups.values() for mask in group)

    # Split-frame null-rotation canary. With g(k,n)=1 and transverse e_i,
    # p=k+(s/2)n, a=k-(s/2)n, J_i=a wedge e_i fixes p and sends e_i to a.
    # On G=p wedge e_i wedge e_j wedge e_l, J_i G=p wedge a wedge e_j wedge e_l.
    # The coefficient of k wedge n in (2p) wedge (2a) is -4s.
    p0, p1 = (2, 0), (0, 1)
    a0, a1 = (2, 0), (0, -1)
    ka_const = p0[0] * a0[1] - p0[1] * a0[0]
    ka_linear = p0[0] * a1[1] + p1[0] * a0[1] - p0[1] * a1[0] - p1[1] * a0[0]
    ka_quad = p1[0] * a1[1] - p1[1] * a1[0]
    assert (ka_const, ka_linear, ka_quad) == (0, -4, 0)

    with PAYLOAD.open("wb") as stream:
        stream.write(b"P06A4H01")
        for h in (3, 5, 7):
            stream.write(struct.pack("<II", h, len(groups[h])))
            stream.write(canonical_bytes(groups[h]))
    mutated_h3 = combine((-2, l3v), (24, lv))
    assert canonical_bytes(mutated_h3) != canonical_bytes(groups[3])
    assert len(mutated_h3) > 0

    receipt = {
        "schema": "p06-grade24-physical84-selector-weight-preflight-v1",
        "passed": True,
        "source": "T(v1+s w1 wedge B), equivalently 2 T(P_G(w1 wedge B)); the factor2 is a unit and does not change selector membership",
        "frame": "p(s)=v1+s w1, s=p², T=t^N, t²=s, F(s)=t^16 T^-1 F(1) T",
        "source_weight_blocks": [
            {"h": h, "terms": len(groups[h]), "max_abs": max(abs(x) for x in groups[h].values()),
             "components": contributions[h], "sha256": hashlib.sha256(canonical_bytes(groups[h])).hexdigest()}
            for h in (3, 5, 7)],
        "exact_radical_preimage_criterion": "For a radical charge R(s)=t T^-1 R(1) T, vanishing in the full image fiber is equivalent to solving F(1) C_(h-1)=R(1) F(1) B_h for each h=3,5,7, where C_(h-1) uses source PBW degrees N=0,2,...,h-1 with s-orders j=(h-1-N)/2. For the constrained image fiber, the same equations are sufficient only with C_(h-1) in the appropriately transported C_sigma lattice. Failure of the full-image solve is already an obstruction. This is not a pointwise F(0) test.",
        "candidate_preimage_degrees": {"h3": [0, 2], "h5": [0, 2, 4], "h7": [0, 2, 4, 6]},
        "raw_null_rotation": "For J_i(s)=(k-(s/2)n) wedge e_i, p(s)=k+(s/2)n and G=p(s) wedge e_i wedge e_j wedge e_l, J_i p=0 and J_i G=-s k wedge n wedge e_j wedge e_l. Since T and Fhat are Lorentz-equivariant, J_i Fhat T(G) lies in s I_C. The same holds for all nine transverse i by covariance.",
        "null_rotation_exact_polynomial_canary": [ka_const, ka_linear, ka_quad],
        "corrected_null_rotation_scope": "Raw J_i vanishing is exact. Corrected J_i agrees on a physical active orbit only after the radical-Q condition is established; this preflight does not claim that condition.",
        "mutation": "Changing the q0 coefficient -3 to -2 changes the h3 canonical payload hash",
        "payload_sha256": sha(PAYLOAD),
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in (GATE, GAMMA)},
        "scope": "This freezes the complete three-block source input and full-versus-constrained preimage criteria. It has not computed F(1) or R(1) on those blocks and therefore makes no selector verdict.",
    }
    RECEIPT.write_text(json.dumps(receipt, sort_keys=True, indent=2) + "\n")
    print(sha(RECEIPT))


if __name__ == "__main__":
    main()
