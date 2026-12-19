#!/usr/bin/env python3
"""Certify that the ten vector-k5 scalar channels cannot repair the six-row residual."""

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
RESIDUAL = BASE / "coupled_vector_320_t4_s3_grade5_frame_candidate_v1.json"
IMAGE = BASE / "coupled_vector_320_t4_s3_vector_scalar_frame_image_v1.json"
OUT = BASE / "coupled_vector_320_t4_s3_vector_scalar_nonrepair_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    residual, image = json.loads(RESIDUAL.read_text()), json.loads(IMAGE.read_text())
    assert residual["passed"] and image["passed"]
    rows = residual["first_nonzero_invariant_rows"]
    assert len(rows) == residual["nonzero_invariant_rows"] == 6
    indices = [item[0] for item in rows]
    assert indices == [25, 29, 31, 57, 61, 63]
    assert all(item[1] != 0 and item[2] == 0 for item in rows)
    assert len(image["columns"]) == 10
    assert all(column["row_values"][136 + index] == [0, 0]
               for column in image["columns"] for index in indices)
    result = {
        "schema": "coupled-vector-320-t4-s3-vector-scalar-nonrepair-v1",
        "passed": True,
        "candidate_nonzero_grade5_rows": rows,
        "vector_k5_scalar_columns_checked": 10,
        "all_ten_image_columns_zero_on_all_six_rows": True,
        "conclusion": "No linear combination of the ten vector-k5 scalar/null-leg channels repairs the displayed 119-label correction on these six invariant rows.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (RESIDUAL, IMAGE, Path(__file__))},
        "boundary": "A nonrepair certificate for ten extra channels and one fixed correction representative. Other old and vector source channels, changes to lower-order representatives, and the complete parent remain open.",
    }
    OUT.write_text(json.dumps(result, sort_keys=True, indent=2) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))


if __name__ == "__main__":
    main()
