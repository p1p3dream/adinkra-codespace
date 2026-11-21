#!/usr/bin/env python3
"""Exact three-row h4 selector obstruction modulo complete N3 corrections."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np

import p06_grade18_geometric_h4_preflight as h4
import p06_grade18_h3_84_typed_nold as a84
import p06_grade24_h3_type768_highest_gate as abstract
import p06_grade24_h3_f1_probe as base
import p06_grade24_h3_right_q_type768_probe as gate
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd
from p06_grade18_h3_n3_full_correction_kernel import HIGHEST, SOURCE44, add_scaled
from p06_curvature_fourform_grade24_selector_weight_preflight import form_source, sign
from p06_grade22_common_parameter_selector_preflight import right_ftr

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
JOIN = BASE / "actual-image-curvature-fourform-grade18-full-eight-stream-rank.json"
JETS = BASE / "actual-image-curvature-fourform-grade18-geometric-common-parameter-jets.json"
HOOK = BASE / "actual-image-curvature-fourform-grade18-hook-selector-independent-audit.json"
KERNEL = BASE / "actual-image-curvature-fourform-grade18-h3-n3-full-correction-kernel.json"
CHARACTER = BASE / "actual-image-curvature-fourform-grade18-h3-type768-character.json"
ROTOR = BASE / "actual-image-curvature-fourform-grade24-unit-spin-rotor-bridge.json"
OUT = BASE / "actual-image-curvature-fourform-grade18-geometric-h4-correction-free-rank.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def determinant3(a: list[list[int]]) -> int:
    return (a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1])
            - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
            + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0]))


def main() -> None:
    join = json.loads(JOIN.read_text())
    jets = json.loads(JETS.read_text())
    hook = json.loads(HOOK.read_text())
    kernel = json.loads(KERNEL.read_text())
    character = json.loads(CHARACTER.read_text())
    rotor_receipt = json.loads(ROTOR.read_text())
    assert join["passed"] and jets["passed"] and hook["passed"] and not hook["valid_selector_inference"] and kernel["passed"]
    assert character["passed"] and rotor_receipt["passed"]
    assert gate.highest_weight_canaries() == (4, 4)
    assert character["target_doubled_highest"] == [3, 3, 3, 1]
    assert kernel["exact_C_sigma_kernel_basis"] == [[0, -13, 9, 0], [0, 0, 0, 1]]
    basis = join["branches"]["plus"]["integer_kernel_basis"]
    assert len(basis) == 5 and all(basis[i][6] == basis[i][7] == 0 for i in range(3))

    gamma = np.frombuffer(base.GAMMA.read_bytes(), dtype="<i2", count=11 * 32 * 32,
                          offset=72).astype(np.int64).reshape(11, 32, 32)
    charge = np.zeros((32, 32), dtype=np.int64)
    for a in range(32):
        charge[a, 31 - a] = sign(a)
    z4 = form_source(gamma, charge, (6, 7, 8, 9), 16)
    forward = np.eye(32, dtype=np.int64) + gamma[0] @ (gamma[1] + gamma[6])
    sources = [h4.rotor_transform(h4.lift(z4, power), forward, 64)
               for power in (4, 2, 0)]
    assert [len(source) for source in sources] == [4004, 364, 4]
    pbw = base.load_pbw()
    inverse_index = {state: index for index, state in enumerate(pbw[0])}
    selected = [(54817, 26898), (5864, 27070), (5737, 5739)]
    rows = []
    raw_rows = []
    term_checks = []
    for input_state, output_state in selected:
        results = [right_ftr(source, input_state, pbw, inverse_index)
                   for source in sources]
        source_values = [result[1].get(output_state, 0) for result in results]
        row = [sum(basis[i][column] * source_values[j]
                   for j, column in enumerate((1, 3, 5))) for i in range(3)]
        rows.append(row)
        raw_rows.append(source_values)
        term_checks.append([result[2] for result in results])
    assert rows == [
        [-12148899840, -94206689280, 58279034880],
        [13073448960, 83501383680, -48603709440],
        [-38060605440, -222670356480, 126411816960],
    ]
    minor = determinant3(rows)
    assert minor == 225237541231804872432549888000
    survivor = [-1176, 701, 888]
    assert all(sum(rows[i][j] * survivor[j] for j in range(3)) == 0
               for i in (0, 1))
    assert sum(rows[2][j] * survivor[j] for j in range(3)) == 921045565440

    highest = json.loads(HIGHEST.read_text())
    typed44 = json.loads(SOURCE44.read_text())
    phases = json.loads(abstract.OUT.read_text())["abstract_spinor_phase_from_physical"]
    sources84 = [a84.records(seed, phases)
                 for seed in highest["envelopes"]["84"]["highest_vectors"]]
    surviving84 = add_scaled({key: -13 * value for key, value in sources84[1].items()},
                             sources84[2], 9)
    surviving44 = {(physical, a, b, c): complex(re, im)
                   for physical, a, b, c, re, im in typed44["source_records"]}
    _, inverse_join = cd.read_join()
    correction_rows = []
    for input_state, _ in selected:
        radial = input_state & 255
        row = []
        for records in (surviving84, surviving44):
            source = a84.fock_source(records, radial, inverse_join)
            components = [{state: value[part] for state, value in source.items() if value[part]}
                          for part in (0, 1)]
            images = [gate.left_f_after_t(component, pbw, inverse_index)[0]
                      for component in components]
            assert images == [{}, {}]
            row.append({"source_support": len(source), "Fhat_support_real": 0,
                        "Fhat_support_imag": 0})
        correction_rows.append(row)
    assert [input_state & 255 for input_state, _ in selected] == [33, 232, 105]

    receipt = {
        "schema": "p06-grade18-geometric-h4-four-copy-diagnostic-v2",
        "passed": False,
        "raw_arithmetic_passed": True,
        "valid_full_selector_inference": False,
        "common_parameter": jets["parameter"],
        "source_scale": "2*T(A') and common unit rotor scale64",
        "right_Q_order": "Fhat left times T times radical right",
        "geometric_basis": ["K0", "K1", "K2"],
        "selected_input_output": selected,
        "raw_source_rows_q2_q4_q6": raw_rows,
        "geometric_target_rows": rows,
        "exact_three_by_three_minor": minor,
        "previous_two_row_kernel": survivor,
        "third_row_on_previous_kernel": 921045565440,
        "direct_PBW_term_checks_by_row_and_source": term_checks,
        "radial_inputs": [33, 232, 105],
        "tested_first_two_factor_N3_correction_basis": kernel["exact_C_sigma_kernel_basis"],
        "correction_Fhat_columns": correction_rows,
        "rank_one_Morita_contract": "For a left-multiplicity source a tensor r and arbitrary right-active spectator y=C_F J^-1 h, X=a y^T tensor r. On input u tensor v, Fhat X has factor y(u) times Fhat(a tensor r(v)); thus a zero radial column remains zero for every y.",
        "type768_target_certification": "B=v2 wedge v3 wedge v4 is the Spin9 84 highest of doubled weight (2,2,2,0); formal r0 is the 16 highest of doubled weight (1,1,1,1). Four raising checks on each pass. The rotor transports both to the unit frame. Their tensor has weight (3,3,3,1), unique to 768 in 84 tensor 16. This identifies the target type, but does not classify the complete correction source after the third Morita spectator is included.",
        "critical_correction_completeness_gap": "The four-copy inventory is only physical84/44 tensor Lambda3(16) in the first two Morita factors. The reduced regular module has a third Spin9-transforming 256-dimensional dual spectator. Other first-two-factor irreps can couple to that spectator to make total type768 corrections. All256 radial-column scans of four chosen lines do not classify those omitted corrections. The rank3 target cannot yet be promoted to a selector no-go.",
        "q2_coefficient_plus_one_mutation_delta_at_5737_to_5739": raw_rows[2][0],
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (JOIN, JETS, HOOK, KERNEL, CHARACTER, ROTOR, HIGHEST, SOURCE44, abstract.OUT,
                          cd.JOIN, base.GAMMA, base.PBW)},
        "scope": "Exact rank3 geometric h4 target. The apparent zero overlap of four tested N3 lines used unrotated split tensor states as unit-Fock labels, so it is a raw diagnostic only. Full triple-factor correction classification and the split-to-unit adapter are absent; no grade18 selector or no-go inference follows.",
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
