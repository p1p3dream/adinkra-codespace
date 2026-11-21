#!/usr/bin/env python3
"""Independent all-row sparse audit of 17 typed grade12 channels."""
from __future__ import annotations
import hashlib
import json
from pathlib import Path

from p06_grade16_geometric_independent_audit import parse, rank_mod
from p06_grade12_geometric_stream_independent_audit import scan_rank

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
PRIMARY = BASE / "actual-image-curvature-fourform-grade12-partial17-stream-rank.json"
GEOMETRIC = BASE / "actual-image-curvature-fourform-grade12-geometric-manifest.json"
HOOKS = BASE / "actual-image-curvature-fourform-grade12-partial17-hook-manifest.json"
GEO_RUN = BASE / "curvature-fourform-grade12-geometric-stream-v1"
HOOK_RUN = BASE / "curvature-fourform-grade12-partial17-stream-v1"
OUT = BASE / "actual-image-curvature-fourform-grade12-partial17-stream-independent-audit.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    receipt = json.loads(PRIMARY.read_text())
    geometric = json.loads(GEOMETRIC.read_text())
    hooks = json.loads(HOOKS.read_text())
    assert receipt["passed"] and not receipt["complete_grade12"]
    assert receipt["typed_columns"] == 17 and receipt["untyped_channels"] == 12
    assert sha(GEOMETRIC) == receipt["input_sha256"][str(GEOMETRIC.relative_to(ROOT))]
    assert sha(HOOKS) == receipt["input_sha256"][str(HOOKS.relative_to(ROOT))]
    entries = [(x, GEO_RUN) for x in geometric["geometric_calibration_columns"]] + [
        (x, HOOK_RUN) for x in hooks["new_typed_hook_columns"]]
    assert len(entries) == 17
    assert receipt["ordered_columns"] == [entry["name"] for entry, _ in entries]
    columns = []
    mode_checks = 0
    for entry, run in entries:
        name, degree = entry["name"], entry["formal_degree"]
        path = run / f"{name}.bin"
        columns.append(parse(path, degree))
        report = json.loads((run / f"{name}.json").read_text())
        assert report["passed"] and report["source_grade"] == degree
        assert report["matrix_cells"] == report["matrix_checks"] == 1639960
        assert sha(path) == receipt["modes"][name]["normal_sha256"]
        for mode in ("replay", "memcheck", "synccheck"):
            assert sha(run / f"{name}-{mode}.bin") == sha(path)
            assert sha(run / f"{name}-{mode}.json") == sha(run / f"{name}.json")
            if mode in ("memcheck", "synccheck"):
                assert (run / f"{name}-{mode}.log").read_text().strip().endswith(
                    "ERROR SUMMARY: 0 errors")
            mode_checks += 1
        assert sha(run / f"{name}-mutation.bin") != sha(path)
        mutant = json.loads((run / f"{name}-mutation.json").read_text())
        assert mutant["passed"]
        assert mutant["membership_nonzero"] == receipt["reports"][name]["mutation_membership_nonzero"]
    results = {}
    for branch, op in (("plus", 1), ("minus", 2)):
        saved = receipt["branches"][branch]
        kernel = saved["C_integer_kernel_basis"]
        assert len(kernel) == 14 and all(len(x) == 17 for x in kernel)
        assert rank_mod(kernel) == 14
        witnesses = [x["row"] for x in saved["C_witnesses"]]
        assert rank_mod(witnesses) == 3
        count = 0
        for channel in (op, 3):
            for cell in set().union(*(col[channel].keys() for col in columns)):
                row = [col[channel].get(cell, 0) for col in columns]
                assert all(sum(a * b for a, b in zip(row, vector)) == 0
                           for vector in kernel)
                count += 1
        assert count == saved["C_rows_checked"] == 60612
        rank, joint_count = scan_rank(columns, (op, 3, 0), 17)
        assert rank == saved["C_plus_Fhat_rank"] == 7
        assert joint_count == saved["joint_rows_checked"]
        assert saved["constrained_longitudinal120_image_rank"] == 4
        results[branch] = {"constraint_rank": 3, "kernel_dimension": 14,
                           "constraint_rows": count, "joint_rank": rank,
                           "joint_rows": joint_count,
                           "nonnull_longitudinal120_image_rank": 4}
    result = {"schema": "p06-grade12-partial17-stream-independent-audit-v1",
              "passed": True, "primary_sha256": sha(PRIMARY),
              "geometric_manifest_sha256": sha(GEOMETRIC),
              "hook_manifest_sha256": sha(HOOKS), "columns": 17,
              "four_mode_binary_identity_checks": mode_checks,
              "branches": results,
              "scope": "Exact all-row sparse rank for nine geometric and eight typed hook regular sources at nonnull longitudinal120. Twelve channels remain, and no null selector or full-grade inference follows."}
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), results)


if __name__ == "__main__":
    main()
