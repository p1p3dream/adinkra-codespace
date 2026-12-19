#!/usr/bin/env python3
"""Independent binding audit of the scoped grade-18 first-selector gate."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
PRIMARY = "actual-image-curvature-fourform-grade18-complete-ambient-selector-no-go.json"


def load(name: str) -> dict:
    return json.loads((P06 / name).read_text())


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def det3(a: list[list[int]]) -> int:
    return (
        a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1])
        - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
        + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0])
    )


def main() -> None:
    p = load(PRIMARY)
    assert p["passed"] and p["source_kernel_dimension_both_branches"] == 5
    assert p["source_constraint_rank_both_branches"] == 3
    for name, expected in p["input_sha256"].items():
        assert sha(ROOT / name) == expected, name

    source = load("actual-image-curvature-fourform-grade18-full-eight-stream-rank.json")
    assert source["passed"] and source["source_channels_complete"]
    assert source["valid_regular_g4_inference"]
    assert len(source["ordered_columns"]) == 8
    for b in ("plus", "minus"):
        assert source["branches"][b]["source_constraint_rank"] == 3
        basis = source["branches"][b]["integer_kernel_basis"]
        assert len(basis) == 5 and all(len(v) == 8 for v in basis)
        assert basis[3][6] == 13 and basis[4][7] == 104
        assert all(v[6] == v[7] == 0 for v in basis[:3])

    hooks = load("actual-image-curvature-fourform-grade18-hook-ambient-n1-selector-gate.json")
    assert hooks["passed"] and hooks["constrained_source_kernel_dimension"] == 5
    assert hooks["K4_height0_target"] == [54817, 26898, -256988160]
    assert hooks["K3_height2_target"] == [54817, 26898, 1713254400]
    assert hooks["hook_coefficients_in_kernel_basis"] == {"K3_q3": 13, "K4_q4": 104}

    rows = p["geometric_h4_rows"]
    assert rows == [x["geometric"] for x in load("actual-image-curvature-fourform-grade18-h4-geometric-three-row-independent-audit.json")["rows"]]
    determinant = det3(rows)
    assert determinant == p["geometric_h4_determinant"] == 450475082463609744865099776000

    n1 = load("actual-image-selector-grade18-h4-n1-weight-row-shortcut.json")
    assert n1["passed"]
    n1_rows = [x for x in n1["entries"] if "sector" in x]
    assert len(n1_rows) == 15
    for i, pair in enumerate(((54817, 26898), (5864, 27070), (27031, 5739))):
        block = n1_rows[5*i:5*i+5]
        assert sum(x["target_weight_columns_scanned_until_first_hit"] for x in block) == 636
        assert all((x["unit_input"], x["unit_output"]) == pair for x in block)
        assert all(x["first_nonzero_raw_weight_basis"] is None for x in block)

    n3_names = [
        "actual-image-selector-grade18-h4-n3-first-row-shortcut.json",
        "actual-image-selector-grade18-h4-n3-second-row-shortcut.json",
        "actual-image-selector-grade18-h4-n3-third-row-shortcut.json",
    ]
    n3_audits = [
        "actual-image-selector-grade18-h4-n3-first-row-independent-audit.json",
        "actual-image-selector-grade18-h4-n3-second-row-independent-audit.json",
        "actual-image-selector-grade18-h4-n3-third-row-independent-audit.json",
    ]
    for name, audit, pair in zip(n3_names, n3_audits, ((54817, 26898), (5864, 27070), (27031, 5739))):
        d, a = load(name), load(audit)
        assert d["passed"] and a["passed"]
        de = [x for x in d["entries"] if "sector" in x]
        assert len(de) == len(a["entries"]) == 5
        assert sum(x["target_weight_columns_scanned_until_first_hit"] for x in de) == 24484
        assert all((x["unit_input"], x["unit_output"]) == pair for x in de)
        assert all(x["first_nonzero_raw_weight_basis"] is None for x in de)
        assert [x["target_weight_columns_scanned_until_first_hit"] for x in de] == [1197, 2447, 2447, 4791, 13602]
        assert [x["raw_target_weight_columns"] for x in a["entries"]] == [1197, 2447, 2447, 4791, 13602]
        assert all(x["all_rows_zero"] and x["unit_input_output"] == list(pair) for x in a["entries"])

    char = load("actual-image-selector-n3-ambient-total768-independent-character.json")
    assert char["passed"] and char["total_type768_multiplicity"] == 140
    assert char["total_raw_target_weight_columns"] == 24484

    receipt = {
        "schema": "p06-grade18-complete-independent-audit-v1",
        "passed": True,
        "primary_sha256": sha(P06 / PRIMARY),
        "input_sha256": {name: sha(P06 / name) for name in [PRIMARY, *n3_names, *n3_audits]},
        "source_kernel_dimension_both_branches": 5,
        "hook_triangular_coefficients": [104, 13],
        "geometric_h4_determinant": determinant,
        "N1_raw_weight_columns_three_rows": 3 * 636,
        "N3_raw_weight_columns_three_rows": 3 * 24484,
        "correction_space_contract": (
            "At the associated graded, the full ambient Cl32 source is the active-left "
            "physical256 times radical Lambda^N(16) times active-right physical256 dual. "
            "The 44+84+128 split exhausts each physical256 factor. At h3 regularity permits "
            "only N3 at s-order0 and N1 at s-order1. The selected-row functional vanishes "
            "on the complete raw target-weight basis before trace, highest, and C_sigma restrictions."
        ),
        "scope": (
            "Only the complete homogeneous grade18 strict polynomial regular-G4 constrained-source "
            "family on common physical84 A'=w1 wedge B. No claim for other grades, mixed grades, "
            "nonregular poles, image-only descent, changed parents, or off-shell completion."
        ),
    }
    out = P06 / "actual-image-curvature-fourform-grade18-complete-independent-audit.json"
    out.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(out)
    print(sha(out))


if __name__ == "__main__":
    main()
