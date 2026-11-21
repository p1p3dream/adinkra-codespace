#!/usr/bin/env python3
"""Bind exact full-j5 source-kernel and scalar-map receipts immutably."""

from hashlib import sha256
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def main():
    names = (
        "theta12_full_j5_mod_gate_v3.json",
        "theta12_full_j5_exact_allrows_export_v1.json",
        "theta12_full_j5_exact_allrows_matrix_v1.tsv",
        "theta12_full_j5_exact_allrows_rhs_v1.tsv",
        "theta12_full_j5_exact_correction_pivots_v1.txt",
        "theta12_full_j5_exact_source_kernel_v1.tsv",
        "theta12_full_j5_exact_source_kernel_v1.log",
        "theta12_full_j5_exact_survivor_scalar_v1.json",
        "theta10_remaining_scalar_46d.json",
    )
    paths = [BASE / name for name in names]
    assert all(path.exists() for path in paths)
    export = json.loads(paths[1].read_text())
    scalar = json.loads(paths[7].read_text())
    assert export["passed"] and scalar["passed"]
    assert export["matrix_sha256"] == digest(paths[2])
    assert export["rhs_sha256"] == digest(paths[3])
    assert scalar["bindings"][str(paths[5].relative_to(ROOT))] == digest(paths[5])
    assert scalar["necessary_source_kernel_dimension"] == 42
    assert scalar["scalar_rank"] == 11
    assert scalar["scalar_rank_by_grade"] == {
        "3": 0, "4": 5, "5": 2, "6": 2, "7": 1, "8": 1,
    }
    lines = paths[5].read_text().splitlines()
    assert lines[0] == "42 50 8 551 1200" and len(lines) == 43
    log = paths[6].read_text()
    assert "all 82 correction dependencies verified on 1200 rows" in log
    assert "kernel target identities 50400" in log
    report = {
        "schema": "direct-splitting-fourform330-theta12-full-j5-exact-kernel-binder-v1",
        "passed": True,
        "correction_rank": 551,
        "source_quotient_rank": 8,
        "necessary_source_kernel_dimension": 42,
        "verified_correction_dependencies": 82,
        "verified_kernel_target_identities": 50400,
        "scalar_rank": 11,
        "scalar_rank_by_grade": scalar["scalar_rank_by_grade"],
        "scalar_minor_row_indices": scalar["minor_row_indices"],
        "scalar_minor_column_indices": scalar["minor_column_indices"],
        "scalar_minor_determinant": scalar["minor_determinant"],
        "bindings": {str(path.relative_to(ROOT)): digest(path) for path in paths},
        "boundary": (
            "The 42-dimensional exact kernel solves only the regular local "
            "first-lift equations through theta11 radical degree five. Its "
            "11-dimensional scalar image is visibility on a necessary space, "
            "not a completed lift or physical scalar survival."
        ),
    }
    output = BASE / "theta12_full_j5_exact_kernel_binder_v1.json"
    output.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(output.relative_to(ROOT)),
                      "sha256": digest(output), "scalar_rank": 11}))


if __name__ == "__main__":
    main()
