#!/usr/bin/env python3
"""Bind producer ambient scans for the two remaining selected11 image factors."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade10_selected11_height_quotient_independent_v1 import rank


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
RAW = BASE / "actual-image-curvature-fourform-grade10-selected11-remaining-image-factors-v1.json"
RAW_AUDIT = BASE / "actual-image-curvature-fourform-grade10-selected11-remaining-image-factors-independent-v1.json"
FIRST = BASE / "actual-image-curvature-fourform-grade10-h12-corrected-image-factor-necessary-independent-v1.json"
FACTOR = BASE / "actual-image-curvature-fourform-grade10-h12-selected11-corrected-image-factor-v1.json"
IMAGE = BASE / "actual-image-curvature-fourform-grade10-selected11-image-quotient-preflight-v1.json"
SOURCE = BASE / "actual-image-curvature-fourform-grade10-h14-two-row-necessary-independent-v1.json"
OUT = BASE / "actual-image-curvature-fourform-grade10-selected11-remaining-two-factors-producer-preflight-v1.json"
COUNTS = {1: 636, 3: 24484, 5: 186679, 7: 477743, 9: 477743, 11: 186679, 13: 24484}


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
    core_paths = (RAW, RAW_AUDIT, FIRST, FACTOR, IMAGE, SOURCE)
    raw, raw_audit, first, factor, image, source = [load_checked(p) for p in core_paths]
    assert raw_audit["passed"] and source["passed"] and first["passed"]
    paths = list(core_paths)
    branches = {}
    for sign in ("plus", "minus"):
        factors = raw["branches"][sign]["remaining_image_factors"]
        assert len(factors) == 2
        first_row = [Fraction(x) for x in factor["branches"][sign]["selected11_source_row"]]
        witnesses = [[Fraction(x) for x in row] for row in
                     image["branches"][sign]["image_witness_rows_on_selected11"]]
        assert len(first_row) == 11 and all(len(row) == 11 for row in witnesses)
        assert rank([first_row, *witnesses], 11) == 3
        assert raw["branches"][sign]["joint_three_image_factor_rank"] == 3
        sectors = {}
        for h, degrees in ((12, (1, 3, 5, 7, 9, 11)),
                           (14, (1, 3, 5, 7, 9, 11, 13))):
            per_height = {}
            for n in degrees:
                path = BASE / (f"actual-image-curvature-fourform-grade10-h{h}-"
                               f"remaining-two-image-factors-n{n}-{sign}-rank-v1.json")
                receipt = load_checked(path)
                assert receipt["branch"] == sign and receipt["radical_degree"] == n
                assert receipt["primitive_weights_for_two_remaining_factors"] == [
                    f["h12_weights" if h == 12 else "h14_weights"] for f in factors]
                key = ("complete_n1_ambient_response_rank_on_remaining_two_factors"
                       if h == 14 and n == 1 else
                       "complete_ambient_response_rank_on_remaining_two_factors")
                kernel_key = ("complete_n1_ambient_response_kernel"
                              if h == 14 and n == 1 else "complete_ambient_response_kernel")
                assert receipt[key] == 0
                assert receipt[kernel_key] == [["1", "0"], ["0", "1"]]
                assert sum(e["raw_target_weight_columns"] for e in receipt["entries"]) == COUNTS[n]
                assert all(e["all_rows_zero"] and e["cumulative_response_rank"] == 0
                           for e in receipt["entries"])
                if h == 12:
                    assert len(receipt["full_pbw_reverse_by_input"]["1"]) == 7
                else:
                    assert len(receipt["full_pbw_reverse_by_input"]["2452"]) == 29
                per_height[str(n)] = {"full_raw_weight_columns": COUNTS[n],
                                      "producer_sha256": sha(path)}
                paths.append(path)
                if h == 12 and n == 1:
                    independent_path = BASE / (f"actual-image-curvature-fourform-grade10-h12-"
                                               f"remaining-two-image-factors-n1-{sign}-independent-v1.json")
                    independent = load_checked(independent_path)
                    assert independent["branch"] == sign and independent["radical_degree"] == 1
                    assert independent["complete_raw_target_weight_basis_zero"]
                    assert independent["complete_raw_target_weight_columns"] == COUNTS[1]
                    assert independent["two_factor_response_rank"] == 0
                    assert independent["primitive_weights_reconstructed"] == receipt["primitive_weights_for_two_remaining_factors"]
                    assert independent["full_pbw_reverse_by_input"] == receipt["full_pbw_reverse_by_input"]
                    per_height[str(n)]["independent_sha256"] = sha(independent_path)
                    paths.append(independent_path)
            sectors[str(h)] = per_height
        branches[sign] = {
            "selected11_source_dimension": 11,
            "rank_of_first_and_two_remaining_image_functionals": 3,
            "conditional_common_kernel_dimension": 8,
            "conditional_nonnull_fhat_image_rank_on_common_kernel": 0,
            "producer_ambient_sectors": sectors,
            "h12_n1_full_independent_two_factor_audit": True,
        }
    report = {
        "schema": "p06-grade10-selected11-remaining-two-factors-producer-preflight-v1",
        "passed": True,
        "branches": branches,
        "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in paths},
        "scope": "Producer-only complete ambient preflight for two complementary selected11 raw image factors, except h12 N1 independently replayed in both branches with full input1 seven-state PBW reverse. Every h12 and h14 ambient degree has rank zero on the two-factor span in producer scans. Together with the independently sealed first image factor, exact source linear algebra gives a conditional selected11 to8 and nonnull Fhat image3 to0 gate. Other ambient degrees still require separate full independent replay and unrestricted controls before any selector exclusion or theorem promotion.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
