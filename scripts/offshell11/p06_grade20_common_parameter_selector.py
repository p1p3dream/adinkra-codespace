#!/usr/bin/env python3
"""Correct common-parameter grade20 selector screen on A'=w1 wedge B."""
from __future__ import annotations

import hashlib
import json
import struct
from collections import Counter
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as base
from p06_curvature_fourform_grade24_selector_weight_preflight import form_source, sign, wedge_l
from p06_grade20_q1_h3_selector_span import h3_action, unit_source
from p06_grade20_q3_h3_selector_span import exterior_transform, formal_from_theta, ftr
from p06_grade20_q3_six_column_join import BASE, OUT as SIX, KERNEL, sha
from p06_psi_gamma_traceless_highest import source_step


ROOT = Path(__file__).resolve().parents[2]
Q3_SOURCE = BASE / "actual-image-curvature-fourform-grade20-q3-20100-longitudinal.bin"
Q3_PAIRING = BASE / "actual-image-curvature-fourform-grade20-q3-20100-field-pairing-independent-audit.json"
Q1_SOURCE = BASE / "actual-image-curvature-fourform-grade20-q1-longitudinal-source.json"
NOLD = BASE / "actual-image-curvature-fourform-grade24-h3-type768-nold-rank.json"
OUT = BASE / "actual-image-curvature-fourform-grade20-common-parameter-selector.json"


def main() -> None:
    six = json.loads(SIX.read_text())
    pairing = json.loads(Q3_PAIRING.read_text())
    q1_source = json.loads(Q1_SOURCE.read_text())
    nold = json.loads(NOLD.read_text())
    assert six["passed"] and six["Fhat_map_rank"] == 3
    assert pairing["passed"] and q1_source["passed"] and nold["passed"]
    raw = base.GAMMA.read_bytes()
    gamma = np.frombuffer(raw, dtype="<i2", count=11 * 32 * 32,
                          offset=72).astype(np.int64).reshape(11, 32, 32)
    identity = np.eye(32, dtype=np.int64)
    charge = np.zeros((32, 32), dtype=np.int64)
    for a in range(32):
        charge[a, 31 - a] = sign(a)
    forward = identity + gamma[0] @ (gamma[1] + gamma[6])
    inverse_rotor = identity - gamma[0] @ (gamma[1] + gamma[6])
    assert np.array_equal(forward @ inverse_rotor, 2 * identity)

    # The common parameter A'=w1 wedge B has i_p A'=B/2 and
    # P_G A'=p wedge B/2, independent of s. Thus each old P_G-composition
    # source is exactly half the archived T(p wedge B) source. The new q1
    # source L^4 Z3(B)/2 has N5 at s0 and starts at h5, not h3.
    zv = form_source(gamma, charge, (6, 7, 8, 9), 16)
    zb = form_source(gamma, charge, (7, 8, 9), 8)
    lv = wedge_l(zv, 1)
    l3v = wedge_l(wedge_l(wedge_l(zv, 1), 2), 3)
    l4b = wedge_l(wedge_l(wedge_l(wedge_l(zb, 1), 2), 3), 4)
    assert {(m & 65535).bit_count() for m in l4b} == {5}
    assert len(l4b) == 2002
    old_sources = []
    for kernel in KERNEL[:2]:
        formal = {mask: kernel[0] * l3v.get(mask, 0) + kernel[2] * lv.get(mask, 0)
                  for mask in set(l3v) | set(lv)}
        raw_unit16 = unit_source(formal, forward)
        assert all(value % 2 == 0 for value in raw_unit16.values())
        old_sources.append({mask: value // 2 for mask, value in raw_unit16.items()})
    assert old_sources[0] == {mask: value // 2 for mask, value in base.load_source()}
    pbw = base.load_pbw()
    inverse = {state: index for index, state in enumerate(pbw[0])}
    h3 = {}
    for state in (54817, 5864):
        h3[str(state)] = []
        for source in old_sources:
            after, output, checks = h3_action(sorted(source.items()), pbw, inverse, state)
            h3[str(state)].append({"F_T_r": [[a, b] for a, b in sorted(output.items())],
                                   "after_T_support": len(after), "direct_term_checks": checks})
    h3_rows = [
        [dict(h3["54817"][i]["F_T_r"]).get(26898, 0) for i in range(2)],
        [dict(h3["5864"][i]["F_T_r"]).get(27070, 0) for i in range(2)],
    ]
    assert h3_rows == [[-10137600, 814387200], [14192640, -404152320]]
    h3_determinant = h3_rows[0][0] * h3_rows[1][1] - h3_rows[0][1] * h3_rows[1][0]
    assert h3_determinant == -7461169790976000

    # The q3 map descends through P_G on the regular source. Since
    # P_G(p wedge B)=s p wedge B=2s P_G(A'), its source on A' is exactly
    # S_q3(p wedge B)/(2s). Construct the latter by lowering the archived
    # D5 highest p=z, B=v1v2v3 through [2,1,0], then inverse Spin rotor.
    blob = Q3_SOURCE.read_bytes()
    assert blob[:8] == b"P06G3LD1"
    count = struct.unpack_from("<I", blob, 8)[0]
    assert count == 1118
    theta = dict(struct.unpack_from("<Iq", blob, 12 + 12 * i) for i in range(count))
    for root in (2, 1, 0):
        theta = source_step(theta, root, False)
    unit = formal_from_theta(theta)
    split8 = exterior_transform(unit, inverse_rotor, 8)
    assert len(split8) == 1826
    split_by_n = {n: {mask: value for mask, value in split8.items()
                      if (mask & 65535).bit_count() == n} for n in (1, 3, 5)}
    assert {n: len(x) for n, x in split_by_n.items()} == {1: 320, 3: 1186, 5: 320}
    assert exterior_transform(split8, forward, 8) == {mask: 64 * value for mask, value in unit.items()}
    # On p wedge B, q3 has t^4 external scaling and dual cyclic boost
    # t^(N-3), t²=s. Its N1/3/5 blocks occur at s^1/2/3.
    # Dividing by 2s to evaluate A' moves them to s^0/1/2,
    # hence h=1/5/9. The h1 block is a Spin9 type768 test.
    assert [(4 + n - 3) // 2 for n in (1, 3, 5)] == [1, 2, 3]
    assert all(value % 2 == 0 for value in split_by_n[1].values())
    q3_h1_split = {mask: value // 2 for mask, value in split_by_n[1].items()}
    q3_h1_unit = exterior_transform(q3_h1_split, forward, 8)
    assert len(q3_h1_unit) == 3676
    h1_after, h1_output, h1_checks = ftr(sorted(q3_h1_unit.items()), 54817, pbw, inverse)
    assert h1_output == {26898: -3294720, 31638: 686400,
                         38433: 3294720, 46953: -686400}
    # K0/K1 have no h1 terms; K2 contributes 440 times this q3 line.
    assert KERNEL[0][5] == KERNEL[1][5] == 0 and KERNEL[2][5] == 440
    h1_k2_canary = 440 * h1_output[31638]
    assert h1_k2_canary == 302016000
    receipt = {
        "schema": "p06-grade20-fourform-common-parameter-selector-v1",
        "passed": False,
        "raw_target_arithmetic_passed": True,
        "valid_selector_inference": False,
        "status": "UNDER_REVIEW",
        "common_parameter": "A'=w1 wedge v2 wedge v3 wedge v4, p(s)=v1+s w1, p²=s, i_p A'=B/2, P_G A'=p wedge B/2",
        "rejected_receipts": ["actual-image-curvature-fourform-grade20-q1-h3-selector-span.json",
                              "actual-image-curvature-fourform-grade20-q3-h3-selector-span.json"],
        "old_composition_h3_scale": "K0/K1 h3 source equals one half of the archived T(p wedge B) source on the same parameter A'",
        "q1_theta22_first_h": 5,
        "q1_theta22_formal_N": 5,
        "q3_relation_identity": "S_q3(p wedge B)=2s S_q3(A') because S_q3 factors through the regular P_G image",
        "q3_theta26_D5_lowering_path": [2, 1, 0],
        "q3_inverse_rotor_roundtrip": True,
        "q3_split_source_scale": 8,
        "q3_split_N_support": {str(n): len(x) for n, x in split_by_n.items()},
        "q3_on_p_wedge_B_s_orders": {"N1": 1, "N3": 2, "N5": 3},
        "q3_on_common_parameter_h_blocks": {"N1": 1, "N3": 5, "N5": 9},
        "h1_q3_unit_source_terms": len(q3_h1_unit),
        "h1_q3_direct_term_checks": h1_checks,
        "h1_q3_after_T_support": len(h1_after),
        "h1_q3_F_T_r": [[a, b] for a, b in sorted(h1_output.items())],
        "h1_K2_type768_canary": [54817, 31638, h1_k2_canary],
        "h1_source_mutation": "Changing K2 q3 coefficient 440 to 441 moves the type768 cell by +686400",
        "h3_K0_K1_actions": h3,
        "h3_K0_K1_two_by_two_rows": h3_rows,
        "h3_K0_K1_two_by_two_determinant": h3_determinant,
        "constrained_preimage": "UNDER REVIEW: the previous N0/N2 correction-space inference omitted the Spin9-active third Morita dual spectator. The displayed reduced-type N_old ranks do not classify all total-type768 corrections.",
        "scope": "Exact common-parameter right-Q target arithmetic only. The grade20 selector no-go claim is withdrawn pending triple-factor constrained correction analysis.",
        "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in (SIX, Q3_SOURCE, Q3_PAIRING, Q1_SOURCE, NOLD, base.PBW, base.GAMMA)},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), h1_k2_canary, h3_determinant)


if __name__ == "__main__":
    main()
