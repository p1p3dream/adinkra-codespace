#!/usr/bin/env python3
"""Complete ambient h0/h2 first-selector obstruction for grade20 four-form sources."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
OUT = BASE / "actual-image-curvature-fourform-grade20-complete-ambient-first-selector-no-go.json"
NAMES = {
    "source": "actual-image-curvature-fourform-grade20-q3-six-column-join.json",
    "source_audit": "actual-image-curvature-fourform-grade20-q3-six-column-independent-audit.json",
    "target": "actual-image-curvature-fourform-grade20-common-parameter-selector.json",
    "target_audit": "actual-image-curvature-fourform-grade20-common-parameter-independent-audit.json",
    "k2": "actual-image-curvature-fourform-grade20-k2-ambient-n0-selector-row.json",
    "k2_audit": "actual-image-curvature-fourform-grade20-k2-combined-independent-audit.json",
    "n0_second": "actual-image-selector-n0-grade20-second-row.json",
    "n0_second_audit": "actual-image-selector-n0-grade20-second-row-independent-audit.json",
    "n2_character": "actual-image-selector-n2-ambient-total768-independent-character.json",
    "n2_rows": "actual-image-selector-n2-weight-row-shortcut.json",
    "n2_rows_audit": "actual-image-selector-n2-weight-rows-independent-audit.json",
    "n2_wedge_audit": "actual-image-selector-n2-radical-wedge-independent-audit.json",
    "fhat_row_audit": "actual-image-selector-n2-selected-fhat-row-independent-audit.json",
    "n2_positive_controls": "actual-image-selector-n2-native-word-independent-controls.json",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    paths = {key: BASE / name for key, name in NAMES.items()}
    data = {key: json.loads(path.read_text()) for key, path in paths.items()}
    assert all(data[key]["passed"] for key in data if key != "target")
    assert data["target"]["raw_target_arithmetic_passed"]
    kernel = data["source_audit"]["integer_kernel_basis"]
    assert len(kernel) == 3 and kernel[2][-1] == 440
    assert data["source"]["Fhat_map_rank"] == 3
    assert data["k2"]["geometric_K2_target"] == 302016000
    assert data["target"]["h3_K0_K1_two_by_two_rows"] == [
        [-10137600, 814387200], [14192640, -404152320]]
    determinant = (-10137600) * (-404152320) - 814387200 * 14192640
    assert determinant == data["target"]["h3_K0_K1_two_by_two_determinant"]
    assert determinant == -7461169790976000
    assert all(all(entry["Fhat_support_real_imag"] == [0, 0]
                   for entry in data["n0_second"]["entries"]) for _ in (0,))
    assert len(data["n2_rows"]["entries"]) == 10  # eight sectors plus two controls
    assert [entry["target_weight_columns_scanned_until_first_hit"]
            for entry in data["n2_rows"]["entries"]
            if "sector" in entry] == [836, 1733, 836, 1733] * 2
    assert all(entry["first_nonzero_raw_weight_basis"] is None
               for entry in data["n2_rows"]["entries"] if "sector" in entry)
    assert all(entry["all_rows_zero"] for entry in data["n2_rows_audit"]["entries"])
    assert data["n2_rows_audit"]["physical44_free_normalization"] == (
        "diagonal 2xy, offdiagonal xy per ordered Cartesian product")
    receipt = {
        "schema": "p06-grade20-complete-ambient-first-selector-no-go-v1",
        "passed": True,
        "constrained_source_dimension": 3,
        "source_kernel_basis": kernel,
        "first_height_k2": 1,
        "k2_target_row": [54817, 31638, 302016000],
        "h0_correction": "Only N0,ord_s0 is regular at h0; all two ambient highest768 lines have zero ket at the selected K2 input.",
        "k2_eliminated": True,
        "remaining_h3_target_two_by_two_rows": data["target"]["h3_K0_K1_two_by_two_rows"],
        "remaining_h3_target_determinant": determinant,
        "h2_correction": "Only N2,ord_s0 and N0,ord_s1. Both selected rows vanish on the complete N2 raw target-weight basis and on the complete two-line N0 highest space after Fhat.",
        "n2_raw_target_weight_columns_per_row": [836, 1733, 836, 1733],
        "n2_target_weight_rows_checked": 10276,
        "representation_argument": "The common-parameter right-Q targets are highest Spin9 type768. Spin9 semisimplicity and Fhat equivariance allow projecting any ambient preimage to its highest768 component. The complete ambient h0 and h2 correction spaces have zero on the selected rows, while the K2 h1 cell and K0/K1 h3 2x2 minor are nonzero. Hence no nonzero combination of the three tested homogeneous grade20 regular source lines satisfies the first selector equation.",
        "scope": "Complete homogeneous grade20 strict polynomial regular-G4 constrained-source family only. No image-only descent, other grades, cross-grade mixing, changed parent, or off-shell irreducibility theorem.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in paths.values()},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), determinant)


if __name__ == "__main__":
    main()
