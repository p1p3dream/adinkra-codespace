#!/usr/bin/env python3
"""One-prime combined k5 j4 image triage, never a rational lift certificate."""

from hashlib import sha256
import json
from pathlib import Path

from direct_splitting_fourform330_d1_320_theta12_k5_mod_j4_preflight import rank

BASE = Path("results/direct_splitting_fourform330_d1_20261031")
PRIME = 65521


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def main():
    data = {}
    inputs = {}
    for label in ("36", "84p", "84n"):
        path = BASE / f"theta12_k5_{label}_mod_j4_image_v2.json"
        data[label] = json.loads(path.read_text())
        assert data[label]["passed"] and data[label]["prime"] == PRIME
        assert data[label]["target_real_rows"] == 356
        inputs[label] = digest(path)
    defects = data["36"]["defect_columns_mod"]
    assert defects == data["84p"]["defect_columns_mod"] == data["84n"]["defect_columns_mod"]
    columns = []
    prefix = []
    for label in ("36", "84p", "84n"):
        columns.extend(data[label]["image_columns_mod"])
        prefix.append({"through": label, "columns": len(columns),
                       "image_rank": rank(columns, PRIME),
                       "plus_first_rank": rank(columns + defects[:1], PRIME),
                       "plus_both_rank": rank(columns + defects, PRIME)})
    result = {"schema": "theta12_k5_36_84_combined_mod_j4_v1", "passed": True,
              "prime": PRIME, "target_real_rows": 356, "prefix": prefix,
              "input_sha256": inputs,
              "boundary": "One-prime modular j4 triage only; 126 branch, exact CRT, alternative correction paths and full first lift remain open."}
    out = BASE / "theta12_k5_36_84_combined_mod_j4.json"
    out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(out, digest(out), prefix)


if __name__ == "__main__":
    main()
