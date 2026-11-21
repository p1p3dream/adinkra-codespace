#!/usr/bin/env python3
"""Exact h3 right-Q type768 screen for the two constrained grade20 lines."""
from __future__ import annotations

import hashlib
import json
import struct
from collections import defaultdict
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as base
import p06_grade24_h3_right_q_type768_probe as gate
from p06_curvature_fourform_grade24_selector_weight_preflight import form_source, sign, wedge_l
from p06_curvature_fourform_grade24_spin_rotor_bridge import expand


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
JOIN = BASE / "actual-image-curvature-fourform-grade20-q1-five-column-join.json"
OUT = BASE / "actual-image-curvature-fourform-grade20-q1-h3-selector-span.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def unit_source(formal: dict[int, int], rotor: np.ndarray) -> dict[int, int]:
    result: dict[int, int] = {}
    for mask, coefficient in formal.items():
        for target, value in expand(mask, coefficient, rotor, 16).items():
            result[target] = result.get(target, 0) + value
    return {mask: value for mask, value in result.items() if value}


def h3_action(records: list[tuple[int, int]], pbw, inverse_index, input_state: int) -> tuple[dict[int, int], dict[int, int], int]:
    prepared = base.terms(records)
    radical = gate.right_charge_input(input_state)
    assert radical
    checks = base.verify_paired_antisymmetry(records, prepared, radical.keys())
    after = defaultdict(int)
    for state, factor in radical.items():
        for target, value in base.source_action(state, prepared).items():
            after[target] += factor * value
    after = {state: value for state, value in after.items() if value}
    output, rows = gate.left_f_after_t(after, pbw, inverse_index)
    assert rows > 0
    return after, output, checks


def main() -> None:
    join = json.loads(JOIN.read_text())
    assert join["passed"] and join["branches"]["C_plus"]["rank"] == 3
    assert join["image_exceptional_cells"] == [892950, 892964, 895820, 895834]
    gate.highest_weight_canaries()
    raw = base.GAMMA.read_bytes()
    gamma = np.frombuffer(raw, dtype="<i2", count=11 * 32 * 32, offset=72).astype(np.int64).reshape(11, 32, 32)
    charge = np.zeros((32, 32), dtype=np.int64)
    for a in range(32):
        charge[a, 31 - a] = sign(a)
    zv = form_source(gamma, charge, (6, 7, 8, 9), 16)
    assert zv == {(1 << 30) | (1 << 31): -16}
    lv = wedge_l(zv, 1)
    l3v = wedge_l(wedge_l(wedge_l(zv, 1), 2), 3)
    assert len(lv) == 14 and len(l3v) == 364
    assert {mask.bit_count() for mask in lv} == {4}
    assert {mask.bit_count() for mask in l3v} == {8}
    assert {(mask & 65535).bit_count() for mask in lv} == {1}
    assert {(mask & 65535).bit_count() for mask in l3v} == {3}

    # On the regular curvature input A(s)=p(s) wedge B, i_p A=s B.
    # At h3, q1 theta22 is delayed to h>=7 (s L^4 Z3(B) has N=5).
    # q1 theta26 and q5 theta30 are likewise absent at h3.
    formal0 = {mask: -3 * l3v.get(mask, 0) + 24 * lv.get(mask, 0)
               for mask in set(l3v) | set(lv)}
    formal1 = {mask: 43 * l3v.get(mask, 0) + 52 * lv.get(mask, 0)
               for mask in set(l3v) | set(lv)}
    rotor = np.eye(32, dtype=np.int64) + gamma[0] @ (gamma[1] + gamma[6])
    unit0 = unit_source(formal0, rotor)
    unit1 = unit_source(formal1, rotor)
    saved = dict(base.load_source())
    assert unit0 == saved
    records0 = sorted(unit0.items())
    records1 = sorted(unit1.items())
    pbw = base.load_pbw()
    inverse = {state: index for index, state in enumerate(pbw[0])}
    after0, out0, checks0 = h3_action(records0, pbw, inverse, 54817)
    after1, out1, checks1 = h3_action(records1, pbw, inverse, 54817)
    assert after0 == {5664: 98304, 22050: 79872, 38433: 30720, 54819: -24576}
    assert out0 == {26898: -20275200, 38433: 20275200}
    after0b, out0b, checks0b = h3_action(records0, pbw, inverse, 5864)
    after1b, out1b, checks1b = h3_action(records1, pbw, inverse, 5864)
    assert out0b == {27070: 28385280, 38635: -28385280}
    assert out1b == {27070: -808304640, 38635: 808304640}
    selected = [[out0[26898], out1[26898]], [out0b[27070], out1b[27070]]]
    determinant = selected[0][0] * selected[1][1] - selected[0][1] * selected[1][0]
    assert determinant == -29844679163904000
    # A one-unit source mutation moves the selected right-Q target.
    mutated_formal = {mask: 44 * l3v.get(mask, 0) + 52 * lv.get(mask, 0)
                      for mask in set(l3v) | set(lv)}
    mutated_unit = unit_source(mutated_formal, rotor)
    _, mutated_out, _ = h3_action(sorted(mutated_unit.items()), pbw, inverse, 54817)
    mutation_delta = mutated_out.get(26898, 0) - out1[26898]
    assert mutation_delta
    # Determine the exact two-column target rank on the first Fock input.
    keys = sorted(set(out0) | set(out1))
    matrix = [[out0.get(state, 0), out1.get(state, 0)] for state in keys]
    minors = [(keys[i], keys[j], matrix[i][0] * matrix[j][1] - matrix[i][1] * matrix[j][0])
              for i in range(len(keys)) for j in range(i + 1, len(keys))]
    nonzero_minors = [item for item in minors if item[2]]
    receipt = {
        "schema": "p06-grade20-fourform-q1-h3-selector-span-v1",
        "passed": False,
        "valid_selector_inference": False,
        "supersession": "Rejected as a common-input grade20 selector test: on the chosen parameter A=p wedge B, P_G A=s A, but the old four-column source terms were evaluated as T(A) without the required factor s. The raw selected-column arithmetic is retained only as a diagnostic.",
        "regular_curvature_input": "A(s)=p(s) wedge v2 wedge v3 wedge v4, p(s)=v1+s w1, i_p A=s B",
        "formal_h3_K0": "-3 L^3 Z4(v1 wedge B)+24 s L Z4(v1 wedge B)",
        "formal_h3_K1": "43 L^3 Z4(v1 wedge B)+52 s L Z4(v1 wedge B)",
        "q1_theta22_h3_delay": "q1 theta22 contribution on this regular curvature input is s L^4 Z3(B), formal N5 and h7, so it cannot enter h3",
        "formal_terms": [len(formal0), len(formal1)],
        "unit_terms": [len(unit0), len(unit1)],
        "direct_pbw_term_checks": [checks0, checks1, checks0b, checks1b],
        "after_T_K0": sorted(after0.items()),
        "after_T_K1": sorted(after1.items()),
        "F_T_r_K0": sorted(out0.items()),
        "F_T_r_K1": sorted(out1.items()),
        "second_test_input_state": 5864,
        "second_after_T_K0": sorted(after0b.items()),
        "second_after_T_K1": sorted(after1b.items()),
        "second_F_T_r_K0": sorted(out0b.items()),
        "second_F_T_r_K1": sorted(out1b.items()),
        "two_input_target_matrix": selected,
        "two_input_target_determinant": determinant,
        "source_mutation": {"K1_L3_coefficient": [43, 44], "first_target_delta": mutation_delta},
        "first_input_target_states": keys,
        "first_input_target_matrix": matrix,
        "first_input_nonzero_minors": nonzero_minors,
        "inference": "None. The missing P_G factor invalidates the prior selector rank conclusion.",
        "scope": "Rejected raw diagnostic only. Recompute on one common parameter input, preferably A'=w1 wedge B where P_G A'=(1/2)p wedge B.",
        "input_sha256": {
            str(JOIN.relative_to(ROOT)): sha(JOIN),
            str(base.SOURCE.relative_to(ROOT)): sha(base.SOURCE),
            str(base.PBW.relative_to(ROOT)): sha(base.PBW),
            str(base.GAMMA.relative_to(ROOT)): sha(base.GAMMA),
        },
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))
    print("matrix", matrix, "nonzero minors", nonzero_minors)


if __name__ == "__main__":
    main()
