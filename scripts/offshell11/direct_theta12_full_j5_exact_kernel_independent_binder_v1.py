#!/usr/bin/env python3
"""Bind independent all-row assembly, exact kernel replay, and scalar rank."""

import hashlib
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
NAMES = [
    "theta12_full_j5_exact_allrows_independent_v1.json",
    "theta12_full_j5_survivor_scalar_independent_v1.json",
    "theta12_full_j5_exact_kernel_binder_v1.json",
    "theta12_full_j5_exact_allrows_matrix_v1.tsv",
    "theta12_full_j5_exact_source_kernel_v1.tsv",
]
REPLAY = Path("/tmp/aux_theta12_full_j5_kernel_replay.tsv")
OUT = BASE / "theta12_full_j5_exact_kernel_independent_binder_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    paths = [BASE / name for name in NAMES]
    allrows, scalar, binder = [json.loads(path.read_text()) for path in paths[:3]]
    assert all(item["passed"] for item in (allrows, scalar, binder))
    assert sha(REPLAY) == sha(paths[4])
    assert allrows["exact_pivot_matrix_shape"] == [1200, 683]
    assert scalar["necessary_kernel_dimension"] == 42
    assert scalar["scalar_rank"] == 11
    assert scalar["scalar_rank_by_grade"] == {"3": 0, "4": 5, "5": 2, "6": 2, "7": 1, "8": 1}
    assert scalar["minor_determinant"] == binder["scalar_minor_determinant"]
    assert binder["correction_rank"] == 551
    assert binder["source_quotient_rank"] == 8
    assert binder["necessary_source_kernel_dimension"] == 42
    assert binder["verified_correction_dependencies"] == 82
    assert binder["verified_kernel_target_identities"] == 50400
    report = {
        "schema": "direct-theta12-full-j5-exact-kernel-independent-binder-v1",
        "passed": True,
        "exact_operator_shape": [1200, 683],
        "correction_rank": 551,
        "correction_dependencies_verified_on_all_rows": 82,
        "source_quotient_rank": 8,
        "necessary_source_kernel_dimension": 42,
        "exact_kernel_target_identities_verified": 50400,
        "remaining_scalar_rank": 11,
        "remaining_scalar_rank_by_grade": scalar["scalar_rank_by_grade"],
        "scalar_minor_determinant": scalar["minor_determinant"],
        "replayed_kernel_sha256": sha(REPLAY),
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in paths},
        "scope": "Independent original-sector full 1200x683 rational operator assembly, separate compiled FLINT exact 551x551 pivot solve with all 1200-row dependency and 42-vector kernel checks, and independent exact 26x42 scalar rank/minor replay. Necessary first-lift kernel only; surviving scalars do not establish a complete first lift or closure.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
