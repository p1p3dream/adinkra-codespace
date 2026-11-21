#!/usr/bin/env python3
"""Complete ambient first-selector gate for the two grade18 hook lines."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
OUT = BASE / "actual-image-curvature-fourform-grade18-hook-ambient-n1-selector-gate.json"
NAMES = {
    "source": "actual-image-curvature-fourform-grade18-full-eight-stream-rank.json",
    "source_audit": "actual-image-curvature-fourform-grade18-full-eight-independent-audit.json",
    "hook_target": "actual-image-curvature-fourform-grade18-hook-common-selector-gate.json",
    "hook_target_audit": "actual-image-curvature-fourform-grade18-hook-selector-independent-audit.json",
    "hook_target_fresh_audit": "actual-image-selector-grade18-hook-target-independent-audit.json",
    "full_n1": "actual-image-curvature-fourform-grade22-all20-ambient-n1-selector-row.json",
    "full_n1_audit": "actual-image-curvature-fourform-grade22-all20-ambient-selector-independent-audit.json",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    paths = {key: BASE / name for key, name in NAMES.items()}
    data = {key: json.loads(path.read_text()) for key, path in paths.items()}
    assert data["source"]["passed"] and data["source_audit"]["passed"]
    assert data["hook_target"]["raw_target_arithmetic_passed"]
    assert data["hook_target_audit"]["passed"]
    assert data["hook_target_fresh_audit"]["passed"]
    assert data["full_n1"]["passed"] and data["full_n1_audit"]["passed"]
    kernel = data["source"]["branches"]["plus"]["integer_kernel_basis"]
    assert len(kernel) == 5 and kernel[3][-2:] == [13, 0]
    assert kernel[4][-2:] == [0, 104]
    hook = data["hook_target"]["hook_gates"]
    assert hook["q4-20010"]["height"] == 0
    assert hook["q4-20010"]["F_T_right_r"][0] == [26898, -2471040]
    assert hook["q3-20100"]["height"] == 2
    assert hook["q3-20100"]["F_T_right_r"][0] == [26898, 131788800]
    assert hook["q3-20100"]["F_T_right_r_input"] == 54817
    assert data["full_n1"]["literal_unit_input_output"] == [54817, 26898]
    assert data["full_n1"]["all_20_ambient_highest_split_kets_zero_before_Fhat"]
    receipt = {
        "schema": "p06-grade18-hook-ambient-n1-selector-gate-v1",
        "passed": True,
        "constrained_source_kernel_dimension": 5,
        "hook_coefficients_in_kernel_basis": {"K3_q3": 13, "K4_q4": 104},
        "K4_height0_target": [54817, 26898, -2471040 * 104],
        "K4_exclusion": "No regular negative-height source correction exists.",
        "K3_height2_target": [54817, 26898, 131788800 * 13],
        "K3_h1_correction": "Only N1,ord_s0 is possible. All 20 ambient highest768 N1 source lines annihilate literal input54817 before Fhat, by the complete triple-Morita row proof.",
        "triangular_consequence": "K4=K3=0 for any first-selector-admissible combination in this tested homogeneous grade18 family; the geometric K0,K1,K2 span remains open at h4.",
        "scope": "Two hook lines of the homogeneous grade18 strict regular-G4 constrained-source family only. No claim on the remaining 3D geometric span, other grades, cross-grade terms, image-only descent or off-shell completion.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in paths.values()},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
