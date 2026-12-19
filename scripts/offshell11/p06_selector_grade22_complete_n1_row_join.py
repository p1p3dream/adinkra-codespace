#!/usr/bin/env python3
"""Join the complete N1 total768 correction basis against the grade22 target row."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
OUT = BASE / "actual-image-selector-grade22-complete-n1-row-join.json"
PATHS = {
    "character": BASE / "actual-image-selector-n1-total768-survivor-character.json",
    "character_independent": BASE / "actual-image-selector-n1-total768-character-independent-audit.json",
    "geometric_highest": BASE / "actual-image-curvature-fourform-grade22-h2-type768-highest-independent-audit.json",
    "geometric_target": BASE / "actual-image-curvature-fourform-grade22-common-parameter-independent-audit.json",
    "source84_16": BASE / "actual-image-selector-n1-84-left16-native-source-membership.json",
    "source84_mutation": BASE / "actual-image-selector-n1-84-left16-native-mutation.json",
    "source44_576": BASE / "actual-image-selector-n1-44-left576-128-source-screen.json",
    "source128": BASE / "actual-image-selector-n1-128-source-membership.json",
    "source128_independent": BASE / "actual-image-selector-n1-128-membership-independent-audit.json",
    "image84_16": BASE / "actual-image-selector-n1-84-left16-right84-unit-rows.json",
    "image84_independent": BASE / "actual-image-selector-n1-84-left16-unit-rows-independent-audit.json",
    "image44_576": BASE / "actual-image-selector-n1-44-total768-physical-frame.json",
    "image44_independent": BASE / "actual-image-selector-n1-44-total768-right-covector-independent-audit.json",
    "image128": BASE / "actual-image-selector-n1-128-live-total768-unit-rows.json",
    "image128_independent": BASE / "actual-image-selector-n1-128-live-unit-rows-independent-audit.json",
    "native_adapter": BASE / "actual-image-selector-split-to-unit-physical-adapter-audit.json",
    "native_adapter_independent": BASE / "actual-image-selector-split-to-unit-physical-adapter-independent-audit.json",
    "global_creator": BASE / "actual-image-selector-native-creator-word-global.json",
    "global_q2": BASE / "actual-image-selector-native-q2-unit-global-identity.json",
    "global_q2_independent": BASE / "actual-image-selector-native-q2-global-independent-audit.json",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    data = {key: json.loads(path.read_text()) for key, path in PATHS.items()}
    assert all(item.get("passed") for item in data.values())
    assert data["character"]["conditional_live_total768_copies_in_these_right_sectors"] == 4
    assert data["source84_16"]["valid_native_split_C_sigma_source_inference"]
    assert data["source84_mutation"]["N_old_support"] == 196
    assert data["source44_576"]["left576_all256_native_split_C_sigma_columns_zero"]
    assert data["source128"]["passed"] and data["source128_independent"]["passed"]
    target = data["geometric_target"]["h2_F_T_right_r"]["54817"]
    assert [26898, 93265920] in target
    image84 = data["image84_16"]["columns"][0]
    image44 = data["image44_576"]["selected_unit_operator_columns"][0]
    image128 = [entry["columns"][0] for entry in data["image128"]["entries"]]
    assert image84["unit_input"] == image44["unit_input"] == 54817
    assert all(entry["unit_input"] == 54817 for entry in image128)
    assert image84["Fhat_support_real_imag"] == [0, 0]
    assert [image44["unit_Fhat_real_support"], image44["unit_Fhat_imag_support"]] == [0, 0]
    assert all(entry["Fhat_support_real_imag"] == [0, 0] for entry in image128)
    receipt = {
        "schema": "p06-selector-grade22-complete-n1-row-join-v1",
        "passed": False,
        "valid_selector_inference": False,
        "status": "PROVISIONAL_REJECTED_AS_NULL_DVR_COMPLETENESS_CLAIM",
        "scoped_selector_inference": "Not established. The four C_sigma survivors are classified in the normalized nonnull z frame; a regular null-DVR source can have a leading N1 coefficient not represented by a pure z-frame C_sigma source because boost transport mixes radical degree and s-valuation. A null leading-symbol/saturation theorem is required.",
        "geometric_type768_highest_unit_row": [54817, 26898, 93265920],
        "complete_total768_N1_source_channels_before_constraints": 20,
        "nonnull_z_frame_pure_N1_C_sigma_surviving_total768_channels": 4,
        "surviving_channels": ["physical84 left16 by right84",
                               "physical44 left576 by right84",
                               "physical128 left231 by right128",
                               "physical128 left36 by right128"],
        "all_four_tested_Fhat_columns_on_literal_unit_input54817_zero": True,
        "highest_weight_argument": "The common A'=w1 wedge B parameter gives B highest84 and transported r0 highest16, hence a unique total Spin9 type768 highest target. Four normalized-nonnull z-frame pure-N1 correction lines have zero Fhat column on unit input54817, while the geometric target row26898 is nonzero. This is a bounded row diagnostic, not a complete intrinsic null-DVR correction quotient.",
        "filtration_boundary": "The h1 N1 correction required by the h2 target is not yet classified as an integral null-DVR lattice. Nonnull z-frame source exclusion cannot substitute for a leading-symbol/saturation certificate.",
        "input_sha256": {key: sha(path) for key, path in PATHS.items()},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
