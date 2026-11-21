#!/usr/bin/env python3
"""Bind independent grade-eight h1 source, target, correction and C rank."""

from fractions import Fraction
import hashlib
import json
from pathlib import Path

from p06_grade8_h1_n0_type768_literal_independent_v1 import exact_rank


ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
MANIFEST = P06 / "actual-image-curvature-fourform-grade8-full47-source-manifest-v1.json"
MANIFEST_AUDIT = P06 / "actual-image-curvature-fourform-grade8-full47-source-manifest-independent-v1.json"
RANK = P06 / "actual-image-curvature-fourform-grade8-full47-allcharge-remote-rank-v1.json"
JET_AUDIT = P06 / "actual-image-curvature-fourform-grade8-q6-theta20-40010-h1-filtered-jet-independent-v1.json"
TARGET_AUDIT = P06 / "actual-image-curvature-fourform-grade8-q6-theta20-40010-h1-input0-full-output-independent-v1.json"
MODULE_AUDIT = P06 / "actual-image-curvature-fourform-grade8-q6-theta20-40010-h1-n0-module-lowering-independent-v1.json"
LITERAL_AUDIT = P06 / "actual-image-curvature-fourform-grade8-q6-theta20-40010-h1-n0-type768-literal-independent-v1.json"
QUOTIENT_AUDIT = P06 / "actual-image-curvature-fourform-grade8-q6-theta20-40010-h1-n0-type768-quotient-independent-v2.json"
PRODUCER = P06 / "actual-image-curvature-fourform-grade8-q6-theta20-40010-h1-first-necessary-binder-v1.json"
OUT = P06 / "actual-image-curvature-fourform-grade8-q6-theta20-40010-h1-first-necessary-binder-independent-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def first_height(entry):
    q, s, d = entry["q"], entry["s_power"], entry["formal_degree"]
    offset = q - 1 - d // 2
    n = max(0, -offset)
    n += (n + offset) & 1
    assert 0 <= d - n <= 16
    return 2 * n + offset + 2 * s


def main():
    assert not OUT.exists()
    paths = (MANIFEST, MANIFEST_AUDIT, RANK, JET_AUDIT,
             TARGET_AUDIT, MODULE_AUDIT, LITERAL_AUDIT, QUOTIENT_AUDIT, PRODUCER)
    manifest, manifest_audit, rank_data, jet, target, module, literal, quotient, producer = [
        json.loads(path.read_text()) for path in paths]
    assert all(item["passed"] for item in
               (manifest, manifest_audit, rank_data, jet, target, module, literal, quotient, producer))
    entries = manifest["entries"]
    assert len(entries) == 47
    heights = [first_height(entry) for entry in entries]
    assert [index for index, height in enumerate(heights) if height == 1] == [28]
    assert entries[28]["q"] == 6 and entries[28]["irrep"] == "40010"
    assert entries[28]["formal_degree"] == 12 and entries[28]["s_power"] == 0
    assert jet["split_support"] == 204
    assert target["full_output_support"] == 36
    assert module["independent_full_module_dimension"] == 768
    assert module["independent_target_weight_multiplicity"] == 12
    assert literal["type768_real_imag_zero_checks"] == 48
    assert literal["source_normalized_value"] == 925650
    assert quotient["ambient_exact_rank_on_72_real_coordinates"] == 18
    assert quotient["with_source_exact_rank"] == 19
    branches = {}
    for sign in ("plus", "minus"):
        branch = rank_data["branches"][sign]
        assert branch["C_exact_rank"] == 3 and branch["C_kernel_dimension"] == 44
        rows = [item["row"] for item in branch["C_witnesses"]]
        assert len(rows) == 3 and all(len(row) == 47 for row in rows)
        coordinate = [0] * 47
        coordinate[28] = 1
        assert exact_rank(rows) == 3
        assert exact_rank(rows + [coordinate]) == 4
        assert producer["branches"][sign]["necessary_dimension_after_h1"] == 43
        branches[sign] = {"C_rank": 3, "C_kernel_dimension": 44,
                          "C_plus_h1_coefficient_rank": 4,
                          "necessary_dimension_after_h1": 43}
    receipt = {
        "schema": "p06-grade8-q6-theta20-40010-h1-first-necessary-binder-independent-v1",
        "passed": True,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in paths},
        "unique_first_height_h1_source_index": 28,
        "complete_source_dimension": 47,
        "source_normalized_literal_row_0_to_36851": 925650,
        "all_relevant_N0_type768_columns_literal_row_zero": True,
        "independent_abstract_module_dimension_per_sector": 768,
        "independent_relevant_weight_multiplicity_per_sector": 12,
        "branches": branches,
        "scope": "One necessary h1 equation in homogeneous grade8 strict regular-G4 common physical84 sources at normalized nonnull p=z. Exact type768 N0 correction quotient and C rank reduce the selected source dimension44 to43 in both signs. Later heights, full selector compatibility, mixed grades, other parent classes and closure are open.",
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT), flush=True)


if __name__ == "__main__":
    main()
