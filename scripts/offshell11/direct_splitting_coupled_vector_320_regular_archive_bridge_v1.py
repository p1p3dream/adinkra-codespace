#!/usr/bin/env python3
"""Bind regular-source coefficients to the archived transverse polynomial lift."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
FILES = {
    "theta2": "coupled_vector_320_regular_theta2_adapter_v1.json",
    "regular_v": "coupled_vector_320_regular_first_lift_v_manifest_v1.json",
    "regular_w": "coupled_vector_320_regular_first_lift_manifest_v1.json",
    "old_v": "coupled_vector_320_theta2_first_lift_witness_v1.json",
    "old_w": "coupled_vector_320_theta2_transverse_first_lift_v1.json",
    "regular_second": "coupled_vector_320_regular_second_lift_exact_v1.json",
    "old_vv": "coupled_vector_320_theta2_second_selected_exact_v1.json",
    "old_vw": "coupled_vector_320_transverse_mixed_second_exact_v1.json",
    "old_ww": "coupled_vector_320_transverse_pure_second_exact_v1.json",
    "third_binder": "coupled_vector_320_transverse_third_polynomial_binder_v2.json",
}
OUT = BASE / "coupled_vector_320_regular_archive_bridge_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def coeffs(terms):
    return {int(index): Fraction(int(num), int(den)) for index, num, den in terms}


def main():
    data = {key: json.loads((BASE / name).read_text()) for key, name in FILES.items()}
    first = {}
    for direction in ("v", "w"):
        regular = data["regular_" + direction]
        old = coeffs(data["old_" + direction]["nonzero_correction_terms"])
        new = {int(k): Fraction(v, regular["source_scale"])
               for k, v in regular["source_weight_by_archived_column"].items()}
        assert new == old, direction
        first[direction] = len(new)
    second = {}
    for power, suffix in enumerate(("vv", "vw", "ww")):
        old = coeffs(data["old_" + suffix]["nonzero_old_fourform_theta6_terms"])
        new = {int(row[0]): Fraction(int(row[1]), int(row[2]))
               for row in data["regular_second"]["correction_coefficients_by_s_power"][power]}
        assert new == {k: -v for k, v in old.items()}, suffix
        second[suffix] = len(new)
    binder = data["third_binder"]
    assert binder["passed"]
    assert set(binder["projected_equation_zero_coefficients"]) == {
        "t^0", "t^1 s^0", "t^1 s^1", "t^2 s^0", "t^2 s^1", "t^2 s^2",
        "t^3 s^0", "t^3 s^1", "t^3 s^2", "t^3 s^3"}
    assert all(v == 0 for v in binder["third_order_full_residual_keys"].values())
    for suffix in ("vv", "vw", "ww"):
        old_path = BASE / FILES["old_" + suffix]
        assert binder["shared_second_order_source_sha256"][suffix] == sha(old_path)
    assert data["theta2"]["passed"]
    assert data["theta2"]["second_jet_to_regular_coefficient"] == "f_ij=-J_ij for i<j"
    receipt = {
        "schema": "coupled-vector-320-regular-archive-bridge-v1",
        "passed": True,
        "momentum": "p=t(v1+s*w1)",
        "theta2_convention": "regular theta2 coefficient is negative archived second jet",
        "theta4_first_correction": "identical archived coefficients",
        "theta4_channel_counts": first,
        "theta6_second_correction": "negative archived coefficients, all channels",
        "theta6_channel_counts": second,
        "third_order_archive": "all four s powers certified for the matching archived representative; regular translation at theta8 follows alternating sign convention, but is not independently replayed here",
        "third_order_full_residual_keys": binder["third_order_full_residual_keys"],
        "boundary": "Coefficient identity through second order and binding to existing third-order archive; not a new regular theta8 forward replay or a fourth-order closure.",
        "input_sha256": {str((BASE / name).relative_to(ROOT)): sha(BASE / name)
                         for name in FILES.values()},
    }
    OUT.write_text(json.dumps(receipt, sort_keys=True, indent=2) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))
    print("theta4", first, "theta6 opposite", second, "third coefficients", len(binder["projected_equation_zero_coefficients"]))


if __name__ == "__main__":
    main()
