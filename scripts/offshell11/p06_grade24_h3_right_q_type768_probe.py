#!/usr/bin/env python3
"""Exact h=3 type768 selector test with cyclic left-F and graded right-Q order."""

from __future__ import annotations

import hashlib
import json
import struct
from collections import defaultdict
from pathlib import Path

import p06_grade24_h3_f1_probe as old
import p06_grade24_h3_type768_highest_gate as abstract


ROOT = Path(__file__).resolve().parents[2]
CYCLIC = ROOT / "docs/constrained-construction-regular-cyclic-source-bridge-proof-20260913.md"
CYCLIC_SHA = "4d4aa0562715fac4402df9f8094c92f043df104695f4c223559d78e28703b823"
OLD = ROOT / "docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-radical-obstruction.json"
OLD_SHA = "fd5ccb04e5ff8d2f69503be67c035b734224e16ed52d8b70381476a63ef3d8bc"
NOLD = ROOT / "docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-nold-rank.json"
NOLD_SHA = "2652bac94dd56d839a9a0e28e803e553690f9c16606beda7c5ee8e612ee3e9c7"
OUT = ROOT / "docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-right-q-obstruction.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def highest_weight_canaries():
    gamma = old.np.array(struct.unpack_from("<11264h", old.GAMMA.read_bytes(), 72),
                         dtype=old.np.int64).reshape(11, 32, 32)
    identity = old.np.eye(32, dtype=old.np.int64)
    p = gamma[1] + gamma[6]
    rotor = identity + gamma[0] @ p
    inverse_numerator = identity - gamma[0] @ p
    assert old.np.array_equal(inverse_numerator @ rotor, 2 * identity)
    e0 = identity[:, 0]
    u = rotor @ e0
    assert [(i, int(u[i])) for i in range(32) if u[i]] == [(0, 1), (16, -1)]
    root_operators = [
        gamma[2] @ gamma[8],
        gamma[3] @ gamma[9],
        gamma[4] @ gamma[10],
        gamma[5] @ gamma[0],
    ]
    for operator in root_operators:
        assert not old.np.any(operator @ e0)
        unit_numerator = rotor @ operator @ inverse_numerator
        assert not old.np.any(unit_numerator @ u)
    # B=v2 wedge v3 wedge v4, using abstract V indices 0,1,2.
    b = (0, 1, 2)
    for root in range(4):
        raised = defaultdict(int)
        for slot, vector in enumerate(b):
            moved = abstract.vector_raise(vector, root)
            if moved is None:
                continue
            target = list(b)
            target[slot] = moved[0]
            if len(set(target)) < 3:
                continue
            inversions = sum(target[i] > target[j]
                             for i in range(3) for j in range(i + 1, 3))
            raised[tuple(sorted(target))] += moved[1] * (-1 if inversions & 1 else 1)
        assert not any(raised.values())
    return 4, 4


def right_charge_input(state):
    """Integer rotor numerator r0=g0-g16, before even T and F."""
    out = defaultdict(int)
    for generator, sign in ((0, 1), (16, -1)):
        coefficient, target = old.generator_action(generator, state)
        if coefficient:
            out[target] += sign * coefficient
    return {key: value for key, value in out.items() if value}


def left_f_after_t(intermediate, pbw, inverse_index):
    """PBW rows are input states; T then F is the saved H*A multiplication."""
    states, starts, sizes, offsets, matrix = pbw
    out = defaultdict(int)
    projector_rows = 0
    for state, coefficient in intermediate.items():
        index = inverse_index[state]
        first, size = starts[index], sizes[index]
        for j in range(size):
            output_index = first + j
            output_state = states[output_index]
            if abs(old.charge(output_state)) != 6:
                continue
            raw_entry = matrix[offsets[index] + j]
            assert raw_entry % 256 == 0
            factor = raw_entry // 256 + (660 if output_index == index else 0)
            if factor:
                projector_rows += 1
                out[output_state] += coefficient * factor
    return {key: value for key, value in out.items() if value}, projector_rows


def main():
    assert sha(CYCLIC) == CYCLIC_SHA
    assert sha(OLD) == OLD_SHA
    assert sha(NOLD) == NOLD_SHA
    old.rotor_charge_canary()
    highest_charge_checks, highest_form_checks = highest_weight_canaries()
    records = old.load_source()
    prepared = old.terms(records)
    pbw = old.load_pbw()
    inverse_index = {state: index for index, state in enumerate(pbw[0])}
    assert len(inverse_index) == 65536
    input_state = 54817
    radical_input = right_charge_input(input_state)
    assert radical_input == {54816: -2}
    direct_checks = old.verify_paired_antisymmetry(
        records, prepared, radical_input.keys()
    )
    assert direct_checks == 1512
    after_t = defaultdict(int)
    for state, radical_coefficient in radical_input.items():
        for output, source_coefficient in old.source_action(state, prepared).items():
            after_t[output] += radical_coefficient * source_coefficient
    after_t = {key: value for key, value in after_t.items() if value}
    assert after_t == {
        5664: 98304,
        22050: 79872,
        38433: 30720,
        54819: -24576,
    }
    ftr, projector_rows = left_f_after_t(after_t, pbw, inverse_index)
    assert ftr == {26898: -20275200, 38433: 20275200}
    assert projector_rows > 0
    mutation_index = 599
    mutation_mask, mutation_coefficient = records[mutation_index]
    assert (mutation_mask, mutation_coefficient) == (2147598336, 3072)
    one_term_coefficient, one_term_target = old.direct_term_action(
        mutation_mask, 54816
    )
    assert (one_term_coefficient, one_term_target) == (2, 38433)
    delta_after_t = {
        one_term_target: radical_input[54816] * one_term_coefficient
    }
    mutation_delta, _ = left_f_after_t(delta_after_t, pbw, inverse_index)
    assert mutation_delta == {26898: 2640, 38433: -2640}
    # Q_r X=-alpha(X)Xr and F*T has even total parity. The overall
    # supersymmetry sign does not change nonvanishing but is recorded.
    q_image = {state: -value for state, value in ftr.items()}
    receipt = {
        "schema": "p06-grade24-h3-type768-right-q-obstruction-v1",
        "passed": False,
        "raw_target_arithmetic_passed": True,
        "valid_selector_inference": False,
        "status": "UNDER_REVIEW",
        "input_sha256": {
            str(CYCLIC.relative_to(ROOT)): CYCLIC_SHA,
            str(old.SOURCE.relative_to(ROOT)): old.SOURCE_SHA,
            str(old.PBW.relative_to(ROOT)): old.PBW_SHA,
            str(old.ROTOR_RECEIPT.relative_to(ROOT)): old.ROTOR_SHA,
            str(NOLD.relative_to(ROOT)): NOLD_SHA,
        },
        "supersedes_rejected_orientation_receipt_sha256": OLD_SHA,
        "matrix_convention": "PBW assemble uses row=input, col=output. Archived H*A applies T then left F. Graded right Q applies r to the test input before T and F.",
        "cyclic_law": "D_theta(Ce_i) Psi(X)=-Psi(g_i X); Q_i X=-alpha(X)g_i; even F and T give Q_r(F T)=-(F T)r.",
        "formal_highest_radical_rotor_numerator": "g0-g16; omit common sqrt(2)",
        "unit_rotated_highest_charge_root_checks": highest_charge_checks,
        "B_highest_form_root_checks": highest_form_checks,
        "source_h3_scaled16_terms": len(records),
        "paired_antisymmetry_direct_checks": direct_checks,
        "test_input_state": input_state,
        "right_radical_input": sorted(radical_input.items()),
        "after_T_scaled16": sorted(after_t.items()),
        "F_T_r_scaled16_sqrt2": sorted(ftr.items()),
        "Q_F_T_scaled16_sqrt2": sorted(q_image.items()),
        "projector_nonzero_row_uses": projector_rows,
        "source_coefficient_mutation": {
            "record_index": mutation_index,
            "old_coefficient": mutation_coefficient,
            "new_coefficient": mutation_coefficient + 1,
            "F_T_r_delta": sorted(mutation_delta.items()),
        },
        "type768_reason": "The restricted input B=v2 wedge v3 wedge v4 is highest 84, formal r0 is highest 16, and weight (3,3,3,1) occurs only in the 768 top summand of 84 tensor 16.",
        "constrained_correction_exclusion": "UNDER REVIEW: the reduced N0/N2 type768 inventory omitted the Spin9-active third Morita dual spectator. The two tested N2 copies are N_old-injective, but the total correction module is not classified.",
        "scope": "Exact right-Q target arithmetic only. The grade24 selector no-go claim is withdrawn pending triple-factor constrained correction analysis.",
    }
    OUT.write_text(json.dumps(receipt, indent=2) + "\n")
    print(OUT)
    print(sha(OUT))


if __name__ == "__main__":
    main()
