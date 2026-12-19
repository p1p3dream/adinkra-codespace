#!/usr/bin/env python3
"""Check the ten saved vector-k5 scalar images on the new grade-four residual."""

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
RESIDUAL = BASE / "coupled_vector_320_t4_s3_grade4_full_frame_join_v1.json"
IMAGE = BASE / "coupled_vector_320_t4_s3_vector_scalar_frame_image_v1.json"
PLAN = BASE / "coupled_vector_320_theta9_frame_query_plan_v1.json"
OUT = BASE / "coupled_vector_320_t4_s3_grade4_vector_scalar_nonrepair_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    residual, image, plan = [json.loads(path.read_text())
                             for path in (RESIDUAL, IMAGE, PLAN)]
    assert all(d["passed"] for d in (residual, image, plan))
    frame = [row for row in plan["rows"] if row["radical_degree"] == 4]
    assert len(frame) == residual["invariant_grade4_rows"] == 136
    assert len(image["columns"]) == 10
    support = [i for i, pair in enumerate(residual["residual_frame_values"])
               if any(pair)]
    assert len(support) == 36
    assert support == list(range(100, 136))
    assert all(frame[i]["target_type"] == "128"
               and frame[i]["spin_copy"] == 1 for i in support)
    assert all(column["row_values"][i] == [0, 0]
               for column in image["columns"] for i in support)
    report = {
        "schema": "coupled-vector-320-t4-s3-grade4-vector-scalar-nonrepair-v1",
        "passed": True,
        "nonzero_residual_rows": support,
        "residual_target_type": "128",
        "residual_spin_copy": 1,
        "tested_vector_k5_scalar_columns": 10,
        "image_zero_on_all_residual_rows": True,
        "input_sha256": {str(p.relative_to(ROOT)): sha(p)
                         for p in (RESIDUAL, IMAGE, PLAN, Path(__file__))},
        "boundary": "The ten saved vector-k5 scalar/null-leg channels alone cannot cancel any of the 36 grade-four invariant residual rows of the displayed representative. Other k5 channels or changes to lower corrections remain available. This is not a parent-family obstruction.",
    }
    OUT.write_text(json.dumps(report, sort_keys=True, separators=(",", ":")) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT), len(support))


if __name__ == "__main__":
    main()
