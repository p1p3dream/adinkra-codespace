#!/usr/bin/env python3
"""Bind the complete independently audited selected11 image-factor gate."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade10_selected11_height_quotient_independent_v1 import dot, nullspace, rank


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
OUT = BASE / "actual-image-curvature-fourform-grade10-selected11-all-image-factors-final-binder-v1.json"
CORE = (
    "actual-image-curvature-fourform-grade10-full38-readiness-i64-independent-audit-v1.json",
    "actual-image-curvature-fourform-grade10-full38-manifest-independent-audit-v1.json",
    "actual-image-curvature-fourform-grade10-full38-stream-independent-audit-v2.json",
    "actual-image-curvature-fourform-grade10-h0-h2-exact-height-correction-independent-audit.json",
    "actual-image-curvature-fourform-grade10-q6-theta22-40010-h0-independent-audit.json",
    "actual-image-curvature-fourform-grade10-h2-four-source-independent-audit.json",
    "actual-image-curvature-fourform-grade10-h4-combined-independent-audit-v1.json",
    "actual-image-curvature-fourform-grade10-post-h4-c-intersection-independent-audit-v1.json",
    "actual-image-curvature-fourform-grade10-h6-final-binder-independent-audit-v1.json",
    "actual-image-curvature-fourform-grade10-h8-five-row-independent-binder-v1.json",
    "actual-image-curvature-fourform-grade10-h10-full-active-two-row-independent-audit-v1.json",
    "actual-image-curvature-fourform-grade10-h12-row0-2-necessary-independent-audit-v1.json",
    "actual-image-curvature-fourform-grade10-h10-row1-3-h12-joint-selected-independent-v1.json",
    "actual-image-curvature-fourform-grade10-h14-two-row-necessary-independent-v1.json",
    "actual-image-curvature-fourform-grade10-h12-h14-selected11-corrected-global-raw-independent-v1.json",
    "actual-image-curvature-fourform-grade10-h12-corrected-image-factor-necessary-independent-v1.json",
    "actual-image-curvature-fourform-grade10-selected11-remaining-image-factors-v1.json",
    "actual-image-curvature-fourform-grade10-selected11-remaining-image-factors-independent-v1.json",
    "actual-image-curvature-fourform-grade10-selected11-image-quotient-preflight-v1.json",
    "actual-image-curvature-fourform-grade10-h12-selected11-corrected-image-factor-v1.json",
    "actual-image-curvature-fourform-grade10-selected11-remaining-two-factors-producer-preflight-v1.json",
    "actual-image-curvature-fourform-grade10-h12-remaining-two-image-factors-controls-independent-v1.json",
    "actual-image-curvature-fourform-grade10-h14-remaining-two-image-factors-controls-independent-v1.json",
)
COUNTS = {1: 636, 3: 24484, 5: 186679, 7: 477743,
          9: 477743, 11: 186679, 13: 24484}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_checked(path):
    receipt = json.loads(path.read_text())
    assert receipt["passed"], path
    for relative, expected in receipt.get("input_sha256", {}).items():
        assert sha(ROOT / relative) == expected, (path, relative)
    return receipt


def main():
    assert not OUT.exists()
    core_paths = [BASE / name for name in CORE]
    core = {path.name: load_checked(path) for path in core_paths}
    paths = list(core_paths)
    get = lambda stem: core[f"actual-image-curvature-fourform-grade10-{stem}"]
    manifest = get("full38-manifest-independent-audit-v1.json")
    readiness = get("full38-readiness-i64-independent-audit-v1.json")
    assert manifest["complete_source_dimension"] == 38
    assert manifest["all_payload_terms_phase_checked"] == 5537356
    assert readiness["complete_abstract_source_dimension"] == readiness["payloads_present"] == 38
    assert readiness["max_membership_i64_bound"] < readiness["i64_limit"]
    gpu = get("full38-stream-independent-audit-v2.json")
    assert gpu["columns"] == 38
    post_h4 = get("post-h4-c-intersection-independent-audit-v1.json")
    h6 = get("h6-final-binder-independent-audit-v1.json")
    h8 = get("h8-five-row-independent-binder-v1.json")
    h10 = get("h10-full-active-two-row-independent-audit-v1.json")
    joint = get("h10-row1-3-h12-joint-selected-independent-v1.json")
    h14 = get("h14-two-row-necessary-independent-v1.json")
    first = get("h12-corrected-image-factor-necessary-independent-v1.json")
    raw = get("selected11-remaining-image-factors-v1.json")
    raw_audit = get("selected11-remaining-image-factors-independent-v1.json")
    image = get("selected11-image-quotient-preflight-v1.json")
    first_raw = get("h12-selected11-corrected-image-factor-v1.json")
    preflight = get("selected11-remaining-two-factors-producer-preflight-v1.json")
    controls = {
        12: get("h12-remaining-two-image-factors-controls-independent-v1.json"),
        14: get("h14-remaining-two-image-factors-controls-independent-v1.json"),
    }
    control_set = {
        (h, item["branch"], item["radical_degree"])
        for h, receipt in controls.items() for item in receipt["controls"]
        if all(any(int(x) for x in pair) for pair in item["exact_weighted_output"])
        and item["exact_weighted_output"] == item["one_record_doubling_delta"]
    }
    expected_controls = {(h, sign, n)
                         for h, degrees in ((12, (1, 3, 5, 7, 9, 11)),
                                            (14, (1, 3, 5, 7, 9, 11, 13)))
                         for sign in ("plus", "minus") for n in degrees}
    assert control_set == expected_controls
    branches = {}
    for sign in ("plus", "minus"):
        assert gpu["branches"][sign]["C_exact_rank"] == 3
        assert gpu["branches"][sign]["C_kernel_dimension"] == 35
        assert post_h4["branches"][sign]["first_h0_h2_h4_relation_rank_on_C_kernel"] == 10
        assert post_h4["branches"][sign]["post_h4_constrained_dimension"] == 25
        assert h6["branches"][sign]["three_independent_h6_relations"] == 3
        assert h6["branches"][sign]["necessary_residual_dimension"] == 22
        assert h8["branches"][sign]["selected_target_rank"] == 5
        assert h8["branches"][sign]["source_dimension_after"] == 17
        assert h10["branches"][sign]["selected_h10_rank"] == 2
        assert h10["branches"][sign]["h10_survivor_dimension"] == 15
        assert joint["branches"][sign]["joint_selected_row_rank"] == 2
        assert joint["branches"][sign]["joint_selected_source_dimension"] == 13
        assert h14["branches"][sign]["two_h14_literal_rows_rank"] == 2
        assert h14["branches"][sign]["selected_source_dimension_after"] == 11
        assert first["branches"][sign]["selected_source_dimension_after_necessary_row"] == 10
        assert first["branches"][sign]["nonnull_fhat_rank_after"] == 2
        assert image["branches"][sign]["nonnull_image_rank"] == 3
        assert raw["branches"][sign]["joint_three_image_factor_rank"] == 3
        assert raw_audit["branches"][sign]["joint_three_raw_fhat_factor_rank"] == 3
        assert raw_audit["branches"][sign]["two_remaining_factors_independent"]
        assert raw_audit["branches"][sign]["output5259_full_pbw_reverse_support"] == 29
        assert preflight["passed"]
        rows = [[Fraction(x) for x in first_raw["branches"][sign]["selected11_source_row"]]]
        rows.extend([[Fraction(x) for x in row] for row in
                     image["branches"][sign]["image_witness_rows_on_selected11"]])
        assert rank(rows, 11) == 3
        kernel = nullspace(rows, 11)
        assert len(kernel) == 8
        assert all(dot(row, vector) == 0 for row in rows for vector in kernel)
        factors = raw["branches"][sign]["remaining_image_factors"]
        sectors = {}
        for h, degrees in ((12, (1, 3, 5, 7, 9, 11)),
                           (14, (1, 3, 5, 7, 9, 11, 13))):
            sectors[str(h)] = {}
            for n in degrees:
                producer_path = BASE / (f"actual-image-curvature-fourform-grade10-h{h}-"
                                        f"remaining-two-image-factors-n{n}-{sign}-rank-v1.json")
                independent_path = BASE / (f"actual-image-curvature-fourform-grade10-h{h}-"
                                           f"remaining-two-image-factors-n{n}-{sign}-independent-v1.json")
                producer, independent = load_checked(producer_path), load_checked(independent_path)
                assert producer["branch"] == independent["branch"] == sign
                assert producer["radical_degree"] == independent["radical_degree"] == n
                weights = [f["h12_weights" if h == 12 else "h14_weights"] for f in factors]
                assert producer["primitive_weights_for_two_remaining_factors"] == weights
                assert independent["primitive_weights_reconstructed"] == weights
                assert independent["full_pbw_reverse_by_input"] == producer["full_pbw_reverse_by_input"]
                assert len(independent["full_pbw_reverse_by_input"]["1" if h == 12 else "2452"]) == (7 if h == 12 else 29)
                assert independent["complete_raw_target_weight_basis_zero"]
                assert independent["two_factor_response_rank"] == 0
                assert independent["complete_raw_target_weight_columns"] == COUNTS[n]
                assert sum(e["raw_target_weight_columns"] for e in producer["entries"]) == COUNTS[n]
                assert sum(e["raw_target_weight_columns"] for e in independent["entries"]) == COUNTS[n]
                assert all(e["all_rows_zero"] for e in producer["entries"] + independent["entries"])
                sectors[str(h)][str(n)] = {
                    "complete_raw_weight_columns": COUNTS[n],
                    "producer_sha256": sha(producer_path),
                    "independent_sha256": sha(independent_path),
                }
                paths.extend((producer_path, independent_path))
        branches[sign] = {
            "complete38_source_dimension": 38,
            "C_kernel_dimension": 35,
            "selected_source_dimension_before_image_factors": 11,
            "first_image_factor_source_dimension_after": 10,
            "three_image_factor_exact_rank_on_selected11": 3,
            "selected_source_dimension_after_all_three_factors": 8,
            "nonnull_fhat_image_rank_before": 3,
            "nonnull_fhat_image_rank_after_all_three_factors": 0,
            "complete_independent_ambient_sectors": sectors,
            "new_complete_ambient_raw_columns_per_branch": 2 * sum(COUNTS[n] for n in (1, 3, 5, 7, 9, 11)) + COUNTS[13],
            "source_kernel_basis": [[str(x) for x in vector] for vector in kernel],
        }
    report = {
        "schema": "p06-grade10-selected11-all-image-factors-final-binder-v1",
        "passed": True,
        "branches": branches,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in paths},
        "scope": "Necessary image exclusion for the complete homogeneous grade10 strict regular-G4 common physical-84 A'=w1 wedge(v2 wedge v3 wedge v4) source family. Full38 source provenance, exact nonnull C kernel, and every selected correction-clean h0 through h14 gate are bound. The first h12 image factor and both complementary h12/h14 factor components annihilate their complete ambient corrections independently on every raw type768 target-weight column, with separate unrestricted nonzero mutation controls. Their three exact source rows span the normalized-nonnull Fhat rowspace on selected11, so Fhat image is zero on the selected8 kernel in both sign branches. A Lorentz-covariant homogeneous regular solution must satisfy these necessary equations at the tested nonnull momentum. This does not establish universal irreducibility, exclude mixed grades, or resolve off-shell parent categories outside the declared family.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
