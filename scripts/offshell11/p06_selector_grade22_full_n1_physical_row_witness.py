#!/usr/bin/env python3
"""Native-frame, unconstrained N1 correction-row witness."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import p06_selector_split_to_unit_fock_adapter as raw
import p06_selector_split_to_unit_physical_adapter_audit as physical
import p06_grade24_h3_f1_probe as pbw_api
import p06_grade24_h3_right_q_type768_probe as fhat_api
import vector_grade14_transverse_scalar_coordinate_charge_dual as split

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
OUT = BASE / "actual-image-selector-grade22-full-n1-physical-row-witness.json"
ADAPTER = BASE / "actual-image-selector-split-to-unit-physical-adapter-audit.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    assert json.loads(ADAPTER.read_text())["passed"]
    rotor = raw.load_h()
    pbw = pbw_api.load_pbw()
    inverse_pbw = {state: i for i, state in enumerate(pbw[0])}
    unit_input, unit_output = 54817, 26898
    inverse_cd = raw.inverse_unit_state(unit_input, rotor)
    terms = []
    total = Fraction(0)
    for (active, radial), coefficient in inverse_cd.items():
        coefficient *= -1 if (active.bit_count() * radial.bit_count()) & 1 else 1
        if active != 181:
            continue
        step, target_radial = split.prime_act(8, radial)
        if not step:
            continue
        ket = physical.physical_basis(55, target_radial, rotor)
        image, _ = fhat_api.left_f_after_t(ket, pbw, inverse_pbw)
        value = image.get(unit_output, 0)
        if value:
            term = coefficient * step * value
            terms.append([radial, str(coefficient), step, target_radial, value, str(term)])
            total += term
    assert terms == [[0, "-1/256", -1, 128, 10560, "165/4"]]
    assert total == Fraction(165, 4)
    receipt = {
        "schema": "p06-selector-grade22-full-n1-physical-row-witness-v1",
        "passed": True,
        "native_physical_adapter_sha256": sha(ADAPTER),
        "unit_input_output": [unit_input, unit_output],
        "split_rank_one_operator": {"active_bra": 181, "active_ket": 55,
                                    "radical_generator": 8},
        "inverse_input_support": len(inverse_cd),
        "contributions": terms,
        "exact_row_coefficient": str(total),
        "scope": "Nonzero Fhat row in the full unconstrained N1 correction space, using the native split constraint basis and correct unit Fock adapter. This rank-one source is not certified C_sigma-admissible and does not establish selector cancellation or a no-go.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (ADAPTER, Path(raw.__file__), pbw_api.PBW, Path(split.__file__))},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
