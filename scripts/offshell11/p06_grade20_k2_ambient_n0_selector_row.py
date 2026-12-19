#!/usr/bin/env python3
"""Complete ambient first-selector correction row for grade20 K2."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
OUT = BASE / "actual-image-curvature-fourform-grade20-k2-ambient-n0-selector-row.json"
NAMES = {
    "character": "actual-image-selector-n0-ambient-total768-independent-character.json",
    "source": "actual-image-selector-n0-total768-highest-physical-sources.json",
    "source_audit": "actual-image-selector-n0-highest-physical-independent-audit.json",
    "row": "actual-image-selector-n0-two-highest-target-row.json",
    "row_audit": "actual-image-selector-n0-two-highest-row-independent-audit.json",
    "target": "actual-image-curvature-fourform-grade20-common-parameter-selector.json",
    "target_audit": "actual-image-curvature-fourform-grade20-common-parameter-independent-audit.json",
    "target_highest_audit": "actual-image-selector-grade20-k2-target-independent-audit.json",
}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    paths = {key: BASE / name for key, name in NAMES.items()}
    data = {key: json.loads(path.read_text()) for key, path in paths.items()}
    assert data["character"]["passed"]
    assert data["source"]["passed"] and len(data["source"]["entries"]) == 2
    assert data["source_audit"]["passed"]
    assert data["row"]["passed"] and data["row_audit"]["passed"]
    assert len(data["row"]["entries"]) == 2
    assert all(entry["split_ket_support"] == 0 for entry in data["row"]["entries"])
    assert data["target"]["h1_K2_type768_canary"] == [54817, 31638, 302016000]
    assert data["target_audit"]["q3_h1_K2_cell"] == [54817, 31638, 302016000]
    assert data["target_highest_audit"]["passed"]
    receipt = {
        "schema": "p06-grade20-k2-ambient-n0-selector-row-v1",
        "passed": True,
        "unit_input_output": [54817, 31638],
        "geometric_K2_target": 302016000,
        "ambient_h0_type768_highest_lines": 2,
        "all_two_ambient_highest_split_kets_zero_before_Fhat": True,
        "height_argument": "h=N+2ord_s with N,ord_s nonnegative. At h0 the only regular correction has N0 and ord_s0.",
        "representation_argument": "The h1 K2 target is highest type768. Fhat is Spin9-equivariant, so any ambient h0 preimage can be highest-projected to the complete two-line type768 basis. Both source lines annihilate literal input54817 before Fhat, but the target output31638 is nonzero.",
        "scope": "Excludes K2 coefficient for the tested homogeneous grade20 strict regular-G4 constrained-source family at its first selector equation. Does not exclude the remaining K0/K1 span, other grades, image-only descent, or mixed architectures.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in paths.values()},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
