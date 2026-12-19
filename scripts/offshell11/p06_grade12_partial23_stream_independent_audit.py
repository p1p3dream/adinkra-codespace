#!/usr/bin/env python3
"""Independent sparse all-row audit of 23/29 grade12 regular sources."""
from __future__ import annotations
import hashlib
import json
from pathlib import Path

from p06_grade16_geometric_independent_audit import parse, rank_mod
from p06_grade12_geometric_stream_independent_audit import scan_rank

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
PRIMARY = BASE / "actual-image-curvature-fourform-grade12-partial23-stream-rank.json"
PART17 = BASE / "actual-image-curvature-fourform-grade12-partial17-stream-rank.json"
REUSE = BASE / "actual-image-curvature-fourform-grade12-five-s-dressed-grade16-reuse.json"
Q3 = BASE / "actual-image-curvature-fourform-grade12-q3-theta18-00100-copies.json"
OUT = BASE / "actual-image-curvature-fourform-grade12-partial23-stream-independent-audit.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    receipt = json.loads(PRIMARY.read_text())
    part17 = json.loads(PART17.read_text())
    reused = json.loads(REUSE.read_text())
    q3 = json.loads(Q3.read_text())
    assert all(x["passed"] for x in (receipt, part17, reused, q3))
    assert receipt["typed_columns"] == 23 and receipt["untyped_channels"] == 6
    assert len(reused["entries"]) == 5
    for path in (PART17, REUSE, Q3):
        assert sha(path) == receipt["input_sha256"][str(path.relative_to(ROOT))]
    geometric = json.loads((BASE / "actual-image-curvature-fourform-grade12-geometric-manifest.json").read_text())
    hooks = json.loads((BASE / "actual-image-curvature-fourform-grade12-partial17-hook-manifest.json").read_text())
    entries = [(x, BASE / "curvature-fourform-grade12-geometric-stream-v1")
               for x in geometric["geometric_calibration_columns"]] + [
               (x, BASE / "curvature-fourform-grade12-partial17-stream-v1")
               for x in hooks["new_typed_hook_columns"]]
    assert len(entries) == 17
    columns = [parse(run / f"{entry['name']}.bin", entry["formal_degree"])
               for entry, run in entries]
    extra = BASE / "curvature-fourform-grade12-partial23-stream-v1"
    name = "q3-theta18-00100-extra"
    assert receipt["ordered_columns"][:17] == part17["ordered_columns"]
    assert receipt["ordered_columns"][17] == name
    assert receipt["ordered_columns"][18:] == [x["grade12_name"] for x in reused["entries"]]
    base = extra / f"{name}.bin"
    columns.append(parse(base, 14))
    report = json.loads((extra / f"{name}.json").read_text())
    assert report["passed"] and report["source_grade"] == 14
    assert report["matrix_cells"] == report["matrix_checks"] == 1639960
    for mode in ("replay", "memcheck", "synccheck"):
        assert sha(extra / f"{name}-{mode}.bin") == sha(base)
        assert sha(extra / f"{name}-{mode}.json") == sha(extra / f"{name}.json")
        if mode != "replay":
            assert (extra / f"{name}-{mode}.log").read_text().strip().endswith(
                "ERROR SUMMARY: 0 errors")
    assert sha(extra / f"{name}-mutation.bin") != sha(base)
    for entry in reused["entries"]:
        assert entry["momentum_degree_grade12"] == entry["momentum_degree_grade16"] + 2
        assert entry["extra_s_power"] == 1
        assert entry["theta_degree"] + entry["formal_degree"] == 32
        payload = ROOT / entry["payload"]
        stream = ROOT / entry["stream"]
        assert sha(payload) == entry["payload_sha256"]
        assert sha(stream) == entry["stream_sha256"]
        for mode in ("replay", "memcheck", "synccheck"):
            assert sha(stream.with_name(stream.stem + f"-{mode}.bin")) == sha(stream)
        columns.append(parse(stream, entry["formal_degree"]))
    assert len(columns) == 23
    results = {}
    for branch, op in (("plus", 1), ("minus", 2)):
        saved = receipt["branches"][branch]
        kernel = saved["C_integer_kernel_basis"]
        assert len(kernel) == 20 and all(len(x) == 23 for x in kernel)
        assert rank_mod(kernel) == 20
        assert rank_mod([x["row"] for x in saved["C_witnesses"]]) == 3
        count = 0
        for channel in (op, 3):
            for cell in set().union(*(col[channel].keys() for col in columns)):
                row = [col[channel].get(cell, 0) for col in columns]
                assert all(sum(a * b for a, b in zip(row, v)) == 0 for v in kernel)
                count += 1
        assert count == saved["C_rows_checked"] == 60612
        rank, joint_count = scan_rank(columns, (op, 3, 0), 23)
        assert rank == saved["C_plus_Fhat_rank"] == 7
        assert joint_count == saved["joint_rows_checked"] == 69658
        assert saved["constrained_longitudinal120_image_rank"] == 4
        results[branch] = {"constraint_rank": 3, "kernel_dimension": 20,
                           "constraint_rows": count, "joint_rank": rank,
                           "joint_rows": joint_count,
                           "nonnull_longitudinal120_image_rank": 4}
    result = {"schema": "p06-grade12-partial23-stream-independent-audit-v1",
              "passed": True, "primary_sha256": sha(PRIMARY),
              "reuse_sha256": sha(REUSE), "q3_extra_source_sha256": sha(Q3),
              "typed_columns": 23, "untyped_channels": 6, "branches": results,
              "scope": "Exact sparse all-row C_sigma/Fhat rank on 23 grade12 regular source columns at normalized nonnull p=z. Five s-dressed grade16 streams are valid only at s=1; null jets and six channels remain open."}
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), results)


if __name__ == "__main__":
    main()
