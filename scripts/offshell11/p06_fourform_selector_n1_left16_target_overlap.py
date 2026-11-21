#!/usr/bin/env python3
"""Bounded grade22 target overlap for the omitted admissible N1 left16 line."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as base
import p06_grade24_h3_right_q_type768_probe as gate
import p06_grade24_h3_type768_physical_source as adapter
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd
from p06_curvature_fourform_grade24_selector_weight_preflight import combine, form_source, sign, wedge_l
from p06_grade20_q1_h3_selector_span import unit_source
from p06_grade22_common_parameter_selector_preflight import right_ftr

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
PROBE = BASE / "actual-image-curvature-fourform-selector-n1-left16-probe.json"
OUT = BASE / "actual-image-curvature-fourform-selector-n1-left16-grade22-overlap.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    probe = json.loads(PROBE.read_text())
    assert probe["passed"] and probe["M_plus_M_minus_and_N_old_all_columns_zero"]
    assert len(probe["Fhat_nonzero_radial_duals"]) == 28
    _, inverse_join = cd.read_join()
    physical = defaultdict(complex)
    triples = {triple: index for index, triple in
               enumerate(itertools.combinations(range(9), 3))}
    for choices in itertools.product(*(adapter.vector_numerators(i) for i in (1, 2, 3))):
        axes = [entry[0] for entry in choices]
        parity = -1 if sum(axes[i] > axes[j] for i in range(3)
                           for j in range(i + 1, 3)) & 1 else 1
        value = parity
        for _, factor in choices:
            value *= factor
        physical[44 + triples[tuple(sorted(axes))]] += value
    active = defaultdict(complex)
    for index, coefficient in physical.items():
        for state, (re, im) in inverse_join[index].items():
            active[state] += coefficient * complex(re, im)
    active = {state: value for state, value in active.items() if value}
    assert active == {232: 32 + 0j}
    y = {state: (-1 if (state & 170).bit_count() & 1 else 1)
         * active.get(state ^ 255, 0) for state in range(256)}
    y = {state: value for state, value in y.items() if value}
    assert y == {23: -32 + 0j}

    gamma = np.frombuffer(base.GAMMA.read_bytes(), dtype="<i2", count=11 * 32 * 32,
                          offset=72).astype(np.int64).reshape(11, 32, 32)
    charge = np.zeros((32, 32), dtype=np.int64)
    for a in range(32):
        charge[a, 31 - a] = sign(a)
    z4 = form_source(gamma, charge, (6, 7, 8, 9), 16)
    z3 = form_source(gamma, charge, (7, 8, 9), 8)
    l2z4 = wedge_l(wedge_l(z4, 1), 2)
    l3z3 = wedge_l(wedge_l(wedge_l(z3, 1), 2), 3)
    formal = combine((10, l2z4), (3, l3z3))
    rotor = np.eye(32, dtype=np.int64) + gamma[0] @ (gamma[1] + gamma[6])
    unit = unit_source(formal, rotor)
    assert len(unit) == 1092
    pbw = base.load_pbw()
    inverse_index = {state: index for index, state in enumerate(pbw[0])}
    target_nonzero = {}
    for radial in range(256):
        state = (23 << 8) | radial
        _, output, _, _ = right_ftr(unit, state, pbw, inverse_index)
        if output:
            target_nonzero[radial] = sorted(output.items())
    assert target_nonzero == {104: [(27543, -54912000), (38763, 54912000)]}
    assert 104 not in probe["Fhat_nonzero_radial_duals"]

    receipt = {
        "schema": "p06-fourform-selector-n1-left16-grade22-overlap-v1",
        "passed": False,
        "raw_split_arithmetic_passed": True,
        "valid_C_sigma_or_overlap_inference": False,
        "basis_gap": "The split tensor source was inserted directly into unit-Fock M/N/Fhat operators without the null Spin rotor.",
        "physical_right84_highest": "B=v2 wedge v3 wedge v4",
        "physical_B_join_active": [[232, 32]],
        "charge_dual_right_covector_y": [[23, -32]],
        "selected_right_active_input": 23,
        "grade22_h2_target_nonzero_radial_columns": {str(k): v for k, v in target_nonzero.items()},
        "left16_C_sigma_admissible_Fhat_nonzero_radial_columns": probe["Fhat_nonzero_radial_duals"],
        "support_intersection": [],
        "rank_one_inverse_Morita": "For the unique left16 tensor right84 highest, X=a y^T tensor r. The right covector y is supported only at active input23. On that input, the grade22 target is supported only at radial104, while the left16 correction Fhat column104 is zero.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (PROBE, cd.JOIN, base.GAMMA, base.PBW)},
        "scope": "Raw unrotated overlap diagnostic only. No C_sigma or grade22 correction-overlap conclusion follows until the tensor-to-unit Fock adapter is certified.",
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
