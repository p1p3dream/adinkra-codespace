#!/usr/bin/env python3
"""Correct-frame counterexample to the purported full-N1 zero selector row."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import p06_grade24_h3_f1_probe as pbw_api
import p06_grade24_h3_right_q_type768_probe as fhat_api
import p06_selector_split_to_unit_fock_adapter as adapter
import vector_grade14_transverse_scalar_coordinate_charge_dual as split
import vector_grade14_strict_source_m_row_exact as mrow
import vector_grade14_strict_source_n_row_exact as nrow

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
ADAPTER = BASE / "actual-image-selector-split-to-unit-fock-adapter.json"
REJECTED = BASE / "actual-image-curvature-fourform-grade22-h1-full-n1-row-exclusion.json"
OUT = BASE / "actual-image-selector-grade22-full-n1-corrected-row-witness.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    assert json.loads(ADAPTER.read_text())["passed"]
    rejected = json.loads(REJECTED.read_text())
    assert not rejected["passed"] and not rejected["valid_selector_inference"]
    h = adapter.load_h()
    pbw = pbw_api.load_pbw()
    inverse_pbw = {state: i for i, state in enumerate(pbw[0])}
    unit_input, unit_output = 54817, 26898
    split_input = adapter.inverse_unit_state(unit_input, h)
    active_bra, active_ket, radical_generator = 181, 55, 8
    contributions = []
    for (active, radial), coefficient in split_input.items():
        if active != active_bra:
            continue
        step, target_radial = split.prime_act(radical_generator, radial)
        if not step:
            continue
        unit_ket = adapter.basis(active_ket, target_radial, h)
        fhat_image, _ = fhat_api.left_f_after_t(unit_ket, pbw, inverse_pbw)
        target_value = fhat_image.get(unit_output, 0)
        if target_value:
            contributions.append({"split_input_radial": radial,
                                  "inverse_coefficient": str(coefficient),
                                  "prime_step": step,
                                  "split_output_radial": target_radial,
                                  "unit_ket_support": len(unit_ket),
                                  "fhat_unit_row": target_value,
                                  "contribution": str(coefficient * step * target_value)})
    total = sum((Fraction(item["contribution"]) for item in contributions), Fraction(0))
    assert len(contributions) == 1
    assert contributions[0] == {
        "split_input_radial": 0,
        "inverse_coefficient": "-1/256",
        "prime_step": -1,
        "split_output_radial": 128,
        "unit_ket_support": 64,
        "fhat_unit_row": -10560,
        "contribution": "-165/4",
    }
    assert total == Fraction(-165, 4)
    check_step, check_radial = split.prime_act(radical_generator, 7)
    assert check_step and check_radial == 135
    split_check = {(active_ket << 8) | check_radial: (check_step, 0)}
    q8 = mrow.project(split_check, 8)
    q3 = mrow.project(split_check, 3)
    nold = nrow.subtract_scaled(nrow.b8_apply_int(q3, nrow.b8_integer_terms(),
                                                   split.charge_dual()), q3, 15360)
    assert not q8 and len(nold) == 24
    assert nold[14215] == (-652950456238080000, 0)
    receipt = {
        "schema": "p06-selector-grade22-full-n1-corrected-row-witness-v1",
        "passed": False,
        "valid_physical_fock_inference": False,
        "superseded_by": "actual-image-selector-grade22-full-n1-physical-row-witness.json",
        "unit_input_output": [unit_input, unit_output],
        "split_rank_one_operator": {"active_ket": active_ket,
                                    "active_bra": active_bra,
                                    "radical_generator": radical_generator,
                                    "radical_action": "split.prime_act"},
        "inverse_unit_input_support": len(split_input),
        "contributions": contributions,
        "exact_row_coefficient": str(total),
        "native_split_constraint_diagnostic": {"dual_column": 7,
                                               "M_q8_support": 0,
                                               "N_old_support": 24,
                                               "first_N_old_cell": [14215, -652950456238080000]},
        "scope": "Rejected diagnostic: U_cd intertwines a different tensor convention from the native split constraint action. The native physical adapter changes this row's sign. No physical selector inference follows from this receipt.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (ADAPTER, REJECTED, pbw_api.PBW, Path(split.__file__),
                                      Path(mrow.__file__), Path(nrow.__file__))},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
