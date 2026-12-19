#!/usr/bin/env python3
"""Bind the complete fixed-arrow first-jet fermion-family exclusion."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
OUT = BASE / "w320_s32_w1408_firstjet_exclusion_binder_v1.json"
RECEIPTS = (
    "w320_mixed_raw69_hom_span_v1",
    "w320_mixed_constant_source_basis_v1",
    "w320_a3_return_degree1_spatial_kernel_v1",
    "w320_a3_return_degree1_covariance_v1",
    "w320_mixed_joint_raw87_separator_v1",
    "s32_extension_separator_v1",
    "s32_extension_independent_v1",
    "s32_two8_separator_v1",
    "w1408_a3_return_inventory_v1",
    "w1408_a3_return_covariance_v1",
    "w1408_raw_source_hom_span_v1",
    "w1408_raw_source_covariance_v1",
    "w1408_two_channel_eight_row_obstruction_v1",
    "w1408_two_channel_eight_independent_v1",
    "w1408_full_raw648_separator_v1",
    "w1408_32basis_separator_independent_v1",
)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    receipts = {}
    links = 0
    for name in RECEIPTS:
        path = BASE / f"{name}.json"
        item = json.loads(path.read_text())
        assert item["passed"]
        for input_path, expected in item.get("input_sha256", {}).items():
            actual = ROOT / input_path
            assert actual.exists() and sha(actual) == expected, (name, input_path)
            links += 1
        receipts[name] = {"sha256": sha(path), "schema": item.get("schema")}
    eight = json.loads((BASE / "w1408_two_channel_eight_row_obstruction_v1.json").read_text())
    independent = json.loads((BASE / "w1408_two_channel_eight_independent_v1.json").read_text())
    s32 = json.loads((BASE / "s32_two8_separator_v1.json").read_text())
    w1408 = json.loads((BASE / "w1408_full_raw648_separator_v1.json").read_text())
    w1408_basis = json.loads((BASE / "w1408_32basis_separator_independent_v1.json").read_text())
    w1408_source = json.loads((BASE / "w1408_raw_source_hom_span_v1.json").read_text())
    w1408_cov = json.loads((BASE / "w1408_raw_source_covariance_v1.json").read_text())
    return_cov = json.loads((BASE / "w1408_a3_return_covariance_v1.json").read_text())
    w320 = json.loads((BASE / "w320_mixed_joint_raw87_separator_v1.json").read_text())
    s32_span = json.loads((BASE / "s32_extension_separator_v1.json").read_text())
    assert eight["W320_raw_columns"] == w320["linear_outer_envelope_columns"] == 87
    assert s32["raw_S32_columns_annihilated"] == 38
    assert s32_span["linear_outer_envelope_dimension"] == 23
    assert w1408["raw_W1408_columns_annihilated"] == 648
    assert w1408["equivariant_W1408_first_jet_outer_dimension"] == 32
    assert w1408_basis["Hom_basis_columns_replayed"] == 32
    assert w1408_source["degree_one_Hom_across_auxiliary_copies"] == 20
    assert w1408_source["constant_Hom_across_auxiliary_copies"] == 6
    assert w1408_cov["all55_two_charge_checks"] == 1980
    assert sum(return_cov["all55_three_input_checks_per_return"].values()) == 330
    assert independent["exact_source_and_augmented_ranks"] == [7, 8]
    weights = [(key, Fraction(value)) for key, value in eight["separator"]]
    rows = {key: [Fraction(value) for value in eight["separator_input_rows"][key]]
            for key, _ in weights}
    assert len(weights) == 8 and all(len(row) == 90 for row in rows.values())
    combined = [sum(weight * rows[key][column] for key, weight in weights)
                for column in range(90)]
    assert combined[:89] == [0] * 89
    assert combined[89] == Fraction(-457380)
    integer_weights = [[key, int(weight * 6)] for key, weight in weights]
    assert [value for _, value in integer_weights] == [6, -2, -2, -2, -1, 1, 22, 2]
    assert 87 + 38 + 648 == 773
    assert 87 + 23 + 32 == 142
    report = {
        "schema": "direct-p04-w320-s32-w1408-firstjet-exclusion-binder-v1",
        "passed": True,
        "momentum": "e0 nonnull",
        "spatial_old_A3_target": [3, 4, 5],
        "old_and_auxiliary_arrows": "archived frozen P04 arrows",
        "old_gauge_presentation": "archived frozen gauge image",
        "total_source_return_degree": 1,
        "raw_column_families_annihilated": {"W320": 87, "S32": 38, "W1408": 648},
        "total_raw_columns_annihilated": 773,
        "relaxed_outer_dimensions": {"W320_raw": 87,
                                     "S32_equivariant": 23,
                                     "W1408_equivariant": 32,
                                     "sum": 142},
        "exact_eight_row_separator_integer_weights": integer_weights,
        "exact_separator_on_all_source_columns_zero": True,
        "exact_separator_on_archived_rhs": str(combined[89]),
        "integer_separator_on_archived_rhs": str(6 * combined[89]),
        "exact_selected_source_and_augmented_ranks": [7, 8],
        "receipt_input_links_verified": links,
        "receipts": receipts,
        "input_sha256": {str(Path(__file__).relative_to(ROOT)): sha(Path(__file__))},
        "scope": "No local Lorentz-equivariant first-jet source-return repair through any combination or multiplicity of S32, W320 and W1408 can satisfy these necessary archived old-three-form reverse and old-gauge equations with the frozen old/auxiliary arrows and gauge presentation. The linear outer envelope relaxes bilinear factorization, so the contradiction applies to factorized realizations inside it. This is not scalar-superfield irreducibility, a universal common-parent theorem, or an off-shell no-go. Other fermion irreps, changed arrows/gauge, higher derivative degrees, nonlocal maps and different parents remain open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), links, combined[89], report["total_raw_columns_annihilated"])


if __name__ == "__main__":
    main()
