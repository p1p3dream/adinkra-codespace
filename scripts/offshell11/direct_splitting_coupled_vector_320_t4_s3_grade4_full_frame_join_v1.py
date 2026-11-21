#!/usr/bin/env python3
"""Join independently assembled k4 and k5/k6 grade-four frame values."""

import hashlib
import json
from math import lcm
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
CANDIDATE = BASE / "coupled_vector_320_t4_s3_grade4_frame_candidate_k5_only_v1.json"
SECONDARY = BASE / "coupled_vector_320_t4_s3_grade4_frame_candidate_v1.json"
K4 = BASE / "coupled_vector_320_t4_s3_grade4_k4_image_v1.json"
REPAIR = BASE / "coupled_vector_320_t4_s3_sixrow_old_repair_v1.json"
OUT = BASE / "coupled_vector_320_t4_s3_grade4_full_frame_join_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    chosen = CANDIDATE if CANDIDATE.exists() else SECONDARY
    candidate, k4, repair = [json.loads(path.read_text())
                             for path in (chosen, K4, REPAIR)]
    assert all(row["passed"] for row in (candidate, k4, repair))
    assert candidate["invariant_grade4_rows"] == k4["invariant_grade4_rows"] == 136
    assert k4["k4_source_terms"] == 29
    assert repair["exact_repair_terms"] and all(
        term["label"].startswith("old_k6_84p_")
        for term in repair["exact_repair_terms"])
    if CANDIDATE.exists() and SECONDARY.exists():
        secondary = json.loads(SECONDARY.read_text())
        assert secondary["passed"]
        assert secondary["integer_multiplier_of_original_defect"] == candidate["integer_multiplier_of_original_defect"]
        assert secondary["frame_residual_values"] == candidate["frame_residual_values"]
    a = candidate["integer_multiplier_of_original_defect"]
    b = k4["integer_multiplier_of_k4_image"]
    common = lcm(a, b)
    residual = [[common // a * pair[0] + common // b * image[0],
                 common // a * pair[1] + common // b * image[1]]
                for pair, image in zip(candidate["frame_residual_values"],
                                       k4["k4_image_frame_values"])]
    assert len(residual) == 136
    report = {
        "schema": "coupled-vector-320-t4-s3-grade4-full-frame-join-v1",
        "passed": True,
        "grade4_closed": not any(any(pair) for pair in residual),
        "invariant_grade4_rows": 136,
        "nonzero_invariant_rows": sum(any(pair) for pair in residual),
        "first_nonzero_invariant_rows": [
            [i, *pair] for i, pair in enumerate(residual) if any(pair)][:12],
        "integer_multiplier_of_original_defect": common,
        "residual_frame_values": residual,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in {chosen, K4, REPAIR, Path(__file__)}
                         | ({CANDIDATE, SECONDARY} if CANDIDATE.exists() and SECONDARY.exists() else set())},
        "proof_scope": "Exact join of independently assembled original-defect-plus-119-k5/k6 frame values and accepted 29-k4 frame image. The later 16-k6 grade-five repair is source-grade six and cannot affect grade four under one theta derivative.",
        "boundary": "Only the fixed fourth-order s3 Spin9-invariant grade-four target for the displayed corrected representative. Other grades, source constraints, intrinsic lattice, gauge quotient, and irreducibility remain separate.",
    }
    OUT.write_text(json.dumps(report, sort_keys=True, separators=(",", ":")) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT), report["nonzero_invariant_rows"])


if __name__ == "__main__":
    main()
