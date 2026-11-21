#!/usr/bin/env python3
"""Independent one-cell corrected-frame N1 operator counterexample."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import p06_grade24_h3_f1_probe as pbw_api
import p06_selector_split_to_unit_fock_adapter as adapter
from p06_grade22_h1_full_n1_row_independent_audit import f_entry
import vector_grade14_transverse_scalar_coordinate_charge_dual as split
import vector_grade14_strict_source_m_row_exact as mrow
import vector_grade14_strict_source_n_row_exact as nrow

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
PRODUCER = P06 / "actual-image-selector-grade22-full-n1-corrected-row-witness.json"
OUT = P06 / "actual-image-selector-grade22-full-n1-corrected-row-independent-audit.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    expected = json.loads(PRODUCER.read_text())
    h = adapter.load_h()
    inverse_input = adapter.inverse_unit_state(54817, h)
    assert len(inverse_input) == 32
    coefficient = inverse_input[(181, 0)]
    assert coefficient == Fraction(-1, 256)
    prime, radial = split.prime_act(8, 0)
    assert (prime, radial) == (-1, 128)
    ket = adapter.basis(55, radial, h)
    assert len(ket) == 64
    pbw = pbw_api.load_pbw()
    inverse_pbw = {state: i for i, state in enumerate(pbw[0])}
    row = sum(value * f_entry(pbw, inverse_pbw, state, 26898)
              for state, value in ket.items())
    assert row == -10560
    total = coefficient * prime * row
    assert total == Fraction(-165, 4)
    # Check no other split input with the selected right bra contributes.
    assert [(radial, str(value)) for (active, radial), value in inverse_input.items()
            if active == 181] == [(0, "-1/256")]
    step, moved = split.prime_act(8, 7)
    test = {(55 << 8) | moved: (step, 0)}
    q8 = mrow.project(test, 8)
    q3 = mrow.project(test, 3)
    nold = nrow.subtract_scaled(nrow.b8_apply_int(q3, nrow.b8_integer_terms(),
                                                   split.charge_dual()), q3, 15360)
    assert not q8 and len(nold) == 24
    assert nold[14215] == (-652950456238080000, 0)
    report = {
        "schema": "p06-grade22-full-n1-corrected-row-independent-audit-v1",
        "passed": False,
        "valid_unit_Fhat_inference": False,
        "valid_unconstrained_counterexample_inference": False,
        "frame_status": "REJECTED_DIFFERENT_TENSOR_CONVENTION: U_cd is not the native B8 source frame",
        "unit_input_output": [54817, 26898],
        "split_operator": {"active_ket": 55, "active_bra": 181,
                           "radical_generator": 8},
        "inverse_input_coefficient": str(coefficient),
        "radial_prime_action": [prime, radial],
        "transported_ket_support": len(ket),
        "direct_PBW_Fhat_row": row,
        "full_operator_row": str(total),
        "native_split_N_old_support": len(nold),
        "native_split_N_old_first_cell": [14215, nold[14215][0]],
        "producer_sha256": sha(PRODUCER),
        "scope": "Preserves raw arithmetic in the U_cd tensor convention only. U_cd is not the native B8 source basis, so this is not a corrected unit-Fock counterexample. Its native split N_old control is nonzero. No C_sigma or selector inference follows.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(OUT, sha(OUT))


if __name__ == "__main__":
    main()
