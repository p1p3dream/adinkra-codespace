#!/usr/bin/env python3
"""Exact rank-one Morita row overlap for one N1 left16 highest source."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import p06_selector_split_to_unit_fock_adapter as adapter

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
FIMAGE = BASE / "actual-image-selector-n1-left16-unit-fhat-full256.json"
U = BASE / "actual-image-selector-split-to-unit-fock-adapter.json"
OUT = BASE / "actual-image-selector-n1-left16-unit-overlap.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    image = json.loads(FIMAGE.read_text())
    assert not image["passed"] and image["dual_columns_checked"] == 256
    assert json.loads(U.read_text())["passed"]
    columns = {row["dual"]: row for row in image["columns"]}
    target_output = "26898"
    supporting_duals = [dual for dual, row in columns.items()
                        if any(row["selected_cells"][target_output])]
    assert supporting_duals == [19]
    assert columns[19]["selected_cells"][target_output] == [6082560, 0]

    h = adapter.load_h()
    grade22_input = adapter.inverse_unit_state(54817, h)
    grade22_radials = sorted({radial for _, radial in grade22_input})
    assert len(grade22_input) == 32 and 19 not in grade22_radials
    assert all(not any(columns[radial]["selected_cells"][target_output])
               for radial in grade22_radials)

    control_input = adapter.inverse_unit_state(27031, h)
    controls = [(active, coefficient) for (active, radial), coefficient in control_input.items()
                if radial == 19]
    assert len(controls) == 1 and controls[0][0] == 237
    assert controls[0][1].numerator == -1 and controls[0][1].denominator == 4096
    assert controls[0][1] * 6082560 == -1485
    receipt = {
        "schema": "p06-selector-n1-left16-unit-overlap-v1",
        "passed": False,
        "valid_physical_fock_inference": False,
        "superseded_by": "actual-image-selector-split-to-unit-physical-adapter-audit.json",
        "target_unit_input_output": [54817, 26898],
        "left16_highest_fhat_supporting_split_radial_duals": supporting_duals,
        "unit_input_inverse_split_support": len(grade22_input),
        "unit_input_inverse_radial_duals": grade22_radials,
        "arbitrary_right_active_bra_overlap": 0,
        "rank_one_formula": "For split rank-one X=a y^T tensor r, Fhat U X U^-1 on unit input u has output-row coefficient sum_(A,R) (U^-1 u)_(A,R) y(A) Fhat U(a tensor r e_R). The only Fhat-supporting R is 19, absent from U^-1(54817); hence zero for every y.",
        "nonzero_control": {"unit_input": 27031, "output": 26898,
                            "split_active": 237, "split_radial": 19,
                            "inverse_coefficient": "-1/4096",
                            "fhat_source_coefficient": 6082560,
                            "rank_one_coefficient_for_y237_1": -1485},
        "scope": "Rejected U_cd overlap diagnostic. The selected zero row was evaluated in the wrong tensor convention; U_phys transport is required. No selector inference follows.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in (FIMAGE, U)},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
