#!/usr/bin/env python3
"""Exact inverse-rotor q3 null jet and complete grade20 h3 right-Q rank."""
from __future__ import annotations

import hashlib
import json
import struct
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as base
import p06_grade24_h3_right_q_type768_probe as gate
from p06_curvature_fourform_grade24_selector_weight_preflight import form_source, sign, wedge_l
from p06_curvature_fourform_grade24_spin_rotor_bridge import expand
from p06_grade20_q3_20100_cyclic_payload import reverse32
from p06_psi_gamma_traceless_highest import source_step


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
Q3_SOURCE = BASE / "actual-image-curvature-fourform-grade20-q3-20100-longitudinal.bin"
Q3_GPU = BASE / "actual-image-curvature-fourform-grade20-q3-20100-cyclic-gpu.bin"
ROTOR = BASE / "actual-image-curvature-fourform-grade24-unit-spin-rotor-bridge.json"
PAIRING = BASE / "actual-image-curvature-fourform-grade20-q3-20100-field-pairing-independent-audit.json"
SIX = BASE / "actual-image-curvature-fourform-grade20-q3-six-column-join.json"
NOLD = BASE / "actual-image-curvature-fourform-grade24-h3-type768-nold-rank.json"
OUT = BASE / "actual-image-curvature-fourform-grade20-q3-h3-selector-span.json"
KERNEL = ((-3, -10, 24, 154, 0, 0),
          (43, -62, 52, 0, 22, 0),
          (-351, -1368, 234, 0, 0, 440))


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def metric(a: int) -> int:
    return 1 if ((a & 21).bit_count() + a.bit_count()) & 1 else -1


def formal_from_theta(state: dict[int, int]) -> dict[int, int]:
    """Physical C transport, cyclic top complement, and field-to-D phase."""
    output = {}
    for mask, value in state.items():
        theta = reverse32(mask)
        factor = -1  # Reversal of 26 exterior labels is odd.
        for i in range(32):
            if mask >> i & 1:
                factor *= sign(i)
        formal = reverse32(theta ^ 0xFFFFFFFF)
        assert formal.bit_count() == 6
        bridge = -1 if (sum(i for i in range(32) if formal >> i & 1) + 21) & 1 else 1
        for i in range(32):
            if formal >> i & 1:
                bridge *= sign(i)
        output[formal] = factor * value * bridge
    assert len(output) == len(state)
    return output


def exterior_transform(source: dict[int, int], rotor: np.ndarray, scale: int) -> dict[int, int]:
    result: dict[int, int] = defaultdict(int)
    for mask, value in source.items():
        for target, coefficient in expand(mask, value, rotor, scale).items():
            result[target] += coefficient
    return {mask: value for mask, value in result.items() if value}


def ftr(records: list[tuple[int, int]], state: int, pbw, inverse) -> tuple[dict[int, int], dict[int, int], int]:
    prepared = base.terms(records)
    radical = gate.right_charge_input(state)
    assert radical
    checks = base.verify_paired_antisymmetry(records, prepared, radical.keys())
    after = defaultdict(int)
    for input_state, factor in radical.items():
        for output_state, value in base.source_action(input_state, prepared).items():
            after[output_state] += factor * value
    after = {key: value for key, value in after.items() if value}
    result, _ = gate.left_f_after_t(after, pbw, inverse)
    return after, result, checks


def main() -> None:
    six = json.loads(SIX.read_text())
    pairing = json.loads(PAIRING.read_text())
    rotor_receipt = json.loads(ROTOR.read_text())
    nold = json.loads(NOLD.read_text())
    assert six["passed"] and six["Fhat_map_rank"] == 3
    assert pairing["passed"] and rotor_receipt["passed"] and nold["passed"]
    gate.highest_weight_canaries()
    blob = Q3_SOURCE.read_bytes()
    assert blob[:8] == b"P06G3LD1"
    count = struct.unpack_from("<I", blob, 8)[0]
    assert count == 1118
    theta = dict(struct.unpack_from("<Iq", blob, 12 + 12 * i) for i in range(count))
    # The Spin10 lowering path sends B=v1v2v3 to B=v2v3v4 while p=z stays fixed.
    unit_original = formal_from_theta(theta)
    for root in (2, 1, 0):
        theta = source_step(theta, root, False)
    assert len(theta) == 1118
    unit = formal_from_theta(theta)
    assert Counter((mask & 65535).bit_count() for mask in unit) == {3: 1118}
    # Independently decode the saved CUDA payload at the original highest B.
    gpu = Q3_GPU.read_bytes()
    assert gpu[:8] == b"P06PSGH1" and struct.unpack_from("<I", gpu, 8)[0] == count
    decoded = {}
    for i in range(count):
        theta_input, value = struct.unpack_from("<Iq", gpu, 12 + 12 * i)
        formal = reverse32(theta_input)
        adapter = -1  # degree-six reversal (-1)^15
        for a in range(32):
            if theta_input >> a & 1:
                adapter *= metric(a if a < 16 else 31 - a)
        decoded[formal] = value * adapter
    assert decoded == unit_original

    gamma = np.frombuffer(base.GAMMA.read_bytes(), dtype="<i2", count=11 * 32 * 32,
                          offset=72).astype(np.int64).reshape(11, 32, 32)
    identity = np.eye(32, dtype=np.int64)
    g = gamma[0] @ (gamma[1] + gamma[6])
    forward = identity + g
    inverse_rotor = identity - g
    assert np.array_equal(forward @ inverse_rotor, 2 * identity)
    split8 = exterior_transform(unit, inverse_rotor, 8)
    assert len(split8) == 1826
    split_by_n = {n: {mask: value for mask, value in split8.items()
                      if (mask & 65535).bit_count() == n} for n in (1, 3, 5)}
    assert {n: len(x) for n, x in split_by_n.items()} == {1: 320, 3: 1186, 5: 320}
    assert exterior_transform(split8, forward, 8) == {mask: 64 * value for mask, value in unit.items()}
    # q3 is cubic in p and the regular curvature input A=p wedge B adds one
    # further p. With dual cyclic boost factor t^(N-3), t²=s, the split N
    # block begins at s^((N+1)/2). Only N1 contributes to h=3.
    h_blocks = {n: 2 * ((n + 1) // 2) + n for n in (1, 3, 5)}
    assert h_blocks == {1: 3, 3: 7, 5: 11}
    q3_h3_split16 = {mask: 2 * value for mask, value in split_by_n[1].items()}
    q3_h3_unit256 = exterior_transform(q3_h3_split16, forward, 16)
    assert len(q3_h3_unit256) == 3676

    c = np.zeros((32, 32), dtype=np.int64)
    for a in range(32):
        c[a, 31 - a] = sign(a)
    zv = form_source(gamma, c, (6, 7, 8, 9), 16)
    zw = form_source(gamma, c, (1, 7, 8, 9), 16)
    lv = wedge_l(zv, 1)
    l3v = wedge_l(wedge_l(wedge_l(zv, 1), 2), 3)
    l3w = wedge_l(wedge_l(wedge_l(zw, 1), 2), 3)
    assert {(mask & 65535).bit_count() for mask in l3v} == {3}
    assert {(mask & 65535).bit_count() for mask in l3w} == {5}
    # Control: the already sealed q0 source on A=p(s) wedge B is exactly
    # L^3 Z4(v1 wedge B)+s L^3 Z4(w1 wedge B). The dual boost exponent
    # (1+N-4)/2 gives j=0,1 for N=3,5, respectively.
    assert [(1 + n - 4) // 2 for n in (3, 5)] == [0, 1]
    sources = []
    for kernel in KERNEL:
        # q0 and q4 are the only old channels with h3 terms on A=p wedge B.
        formal_old = {mask: kernel[0] * l3v.get(mask, 0) + kernel[2] * lv.get(mask, 0)
                      for mask in set(l3v) | set(lv)}
        unit_old256 = {mask: 16 * value for mask, value in exterior_transform(formal_old, forward, 16).items()}
        full = defaultdict(int, unit_old256)
        if kernel[5]:
            for mask, value in q3_h3_unit256.items():
                full[mask] += kernel[5] * value
        sources.append({mask: value for mask, value in full.items() if value})
    assert [len(x) for x in sources] == [1512, 1512, 5188]
    assert sources[0] == {mask: 16 * value for mask, value in base.load_source()}

    pbw = base.load_pbw()
    inverse = {state: index for index, state in enumerate(pbw[0])}
    data = {}
    checks = 0
    for state in (54817, 5864):
        data[str(state)] = []
        for source in sources:
            after, output, count_checks = ftr(sorted(source.items()), state, pbw, inverse)
            checks += count_checks
            data[str(state)].append({"after_T": [[a, b] for a, b in sorted(after.items())],
                                     "F_T_r": [[a, b] for a, b in sorted(output.items())]})
    assert data["54817"][0]["F_T_r"] == [[26898, -324403200], [38433, 324403200]]
    assert data["54817"][2]["F_T_r"] == [[26898, -188721561600], [31638, 2416128000],
                                          [38433, 188721561600], [46953, -2416128000]]
    assert data["5864"][0]["F_T_r"] == [[27070, 454164480], [38635, -454164480]]
    rows = []
    for state, output in ((54817, 26898), (5864, 27070), (54817, 31638)):
        row = [dict(data[str(state)][i]["F_T_r"]).get(output, 0) for i in range(3)]
        rows.append([state, output, *row])
    assert rows == [[54817, 26898, -324403200, 26060390400, -188721561600],
                    [5864, 27070, 454164480, -12932874240, 94887936000],
                    [54817, 31638, 0, 0, 2416128000]]
    a, b, d = (row[2:] for row in rows)
    determinant = d[2] * (a[0] * b[1] - a[1] * b[0])
    assert determinant == -18459792634604811190272000000
    receipt = {
        "schema": "p06-grade20-fourform-q3-h3-selector-span-v1",
        "passed": False,
        "valid_selector_inference": False,
        "supersession": "Rejected as a common-input grade20 selector test: on A=p wedge B, P_G A=s A, but the old P_G-composition terms were evaluated without s. The q3 inverse-rotor split and PBW arithmetic remain raw diagnostics only.",
        "regular_input": "A(s)=p(s) wedge v2 wedge v3 wedge v4, p(s)=v1+s w1",
        "theta26_D5_lowering_path": [2, 1, 0],
        "cyclic_original_GPU_roundtrip": True,
        "inverse_rotor_roundtrip": "Lambda^6(H) Lambda^6(H_inverse)=64 I, exact on all 1118 unit-source terms",
        "split_source_scale": 8,
        "split_source_terms_by_N": {str(n): len(x) for n, x in split_by_n.items()},
        "split_source_h_by_N": {str(n): h for n, h in h_blocks.items()},
        "dual_boost_control": "For q0 on the same A(s), split L^3 Z4(v1 B) has N3 at s0 and L^3 Z4(w1 B) has N5 at s1; exponent j=(1+N-4)/2 reproduces both. For q3 p^3 A, j=(4+N-3)/2=(N+1)/2.",
        "q3_h3_unit_source_scale": 256,
        "q3_h3_unit_source_terms": len(q3_h3_unit256),
        "kernel_h3_unit_source_terms": [len(x) for x in sources],
        "direct_PBW_term_checks": checks,
        "two_input_actions": data,
        "three_by_three_target_rows": rows,
        "three_by_three_target_determinant": determinant,
        "constrained_preimage_exclusion": "Not inferred. The raw target rank was formed from mismatched parameter inputs.",
        "scope": "Rejected raw q3 inverse-rotor and PBW diagnostic. Recompute all six maps on the same parameter A'=w1 wedge B before selector inference.",
        "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in (Q3_SOURCE, Q3_GPU, ROTOR, PAIRING, SIX, NOLD, base.PBW, base.GAMMA)},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), determinant)


if __name__ == "__main__":
    main()
