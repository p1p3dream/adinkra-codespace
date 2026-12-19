#!/usr/bin/env python3
"""Authenticate full-range cubic output and compare it with a disjoint replay."""

import argparse
import hashlib
import json
import re
from pathlib import Path

import numpy as np

SCHEMA = "11d-primal-weyl-cubic-pbw-sketch-shard-v1"
LEADING_SCHEMA = "11d-primal-weyl-leading-pbw-sketch-shard-v1"
PRIMES = (1073741783, 1073741723, 1073741719)
ROWS = 109824
LEADING_ROWS = 25344
DIGEST = re.compile("[0-9a-f]{64}")


def require(test, reason):
    if not test:
        raise ValueError(reason)


def load_shard(report_path, kind="cubic", physical_x5=False):
    schema, rows = {"cubic": (SCHEMA, ROWS), "leading": (LEADING_SCHEMA, LEADING_ROWS)}[kind]
    report = json.loads(report_path.read_text())
    if physical_x5:
        schema = f"11d-primal-physical-x5-highest-{kind}-pbw-sketch-shard-v1"
        require(DIGEST.fullmatch(report.get("physical_x5_readout_sha256") or ""), "missing post-hook readout hash")
        require(report.get("integer_plan_input_scale") == 8, "missing exact compact-plan rescaling")
    group, start, end, total = (
        report[k] for k in ("group", "word_start", "word_end_exclusive", "word_count_total")
    )
    require(report["schema"] == schema and report["event"] == f"{kind}_shard_published", "invalid shard schema")
    require(0 <= group < 44 and 0 <= start < end <= total, "invalid group or word interval")
    require(report["next_word"] == end, "incomplete word interval")
    require(report_path.name == f"{kind}-g{group:02}-w{start:05}-{end:05}.json", "filename does not bind interval")
    require(tuple(report["primes"]) == PRIMES and report["rows_per_column"] == rows, "wrong row shape")
    require(report["row_layout"] == "prime-column-row-gaussian-u32-le", "wrong binary layout")
    lanes = report["ordinals"]
    require(1 <= len(lanes) <= 3 and lanes == sorted(set(lanes)), "invalid source columns")
    require(all(0 <= column < 77 for column in lanes), "source column out of range")
    for key in ("plan_sha256", "source_group_sha256", "source_pbw_plan_sha256", "rows_sha256"):
        require(DIGEST.fullmatch(report[key]), f"invalid digest: {key}")
    require(len(report["source_sha256_by_lane"]) == len(lanes), "source hash lane count changed")
    require(all(DIGEST.fullmatch(s) for s in report["source_sha256_by_lane"]), "invalid lane source hash")
    require(len(report["raw_terms_by_lane"]) == len(lanes), "raw term lane count changed")
    require(all(isinstance(n, int) and n >= 0 for n in report["raw_terms_by_lane"]), "invalid raw term count")
    data = report_path.with_suffix(".rows").read_bytes()
    require(len(data) == 3 * len(lanes) * rows * 8, "invalid binary row length")
    require(hashlib.sha256(data).hexdigest() == report["rows_sha256"], "binary row digest mismatch")
    values = np.frombuffer(data, dtype="<u4").reshape(3, len(lanes), rows, 2)
    for slot, prime in enumerate(PRIMES):
        require((values[slot] < prime).all(), "out-of-field coefficient")
    require(int(np.count_nonzero(values.any(axis=3))) == report["nonzero"], "nonzero count mismatch")
    return report, values


def check(whole_path, shard_dir, legacy_path):
    whole, expected = load_shard(whole_path)
    require(whole["word_start"] == 0 and whole["word_end_exclusive"] == whole["word_count_total"],
            "whole result does not cover the source plan")
    paths = sorted(shard_dir.glob(f"cubic-g{whole['group']:02}-w*.json"))
    require(len(paths) >= 2, "expected at least two disjoint replay ranges")
    summed = np.zeros(expected.shape, dtype=np.uint32)
    cursor = 0
    raw = [0] * len(whole["ordinals"])
    use = ("group", "word_count_total", "source_group_sha256", "source_pbw_plan_sha256", "plan_sha256", "ordinals")
    for path in paths:
        part, partial = load_shard(path)
        require(all(part[k] == whole[k] for k in use), "shard identity differs from whole result")
        require(part["word_start"] == cursor, "replay ranges overlap or leave a gap")
        cursor = part["word_end_exclusive"]
        for lane, count in enumerate(part["raw_terms_by_lane"]):
            raw[lane] += count
        for slot, prime in enumerate(PRIMES):
            # Both addends are below 2^30, so u32 addition cannot wrap.
            summed[slot] = (summed[slot] + partial[slot]) % prime
    require(cursor == whole["word_count_total"], "replay does not cover source plan")
    require(raw == whole["raw_terms_by_lane"], "replay raw term count differs")
    require(np.array_equal(summed, expected), "shard sum differs from full CUDA replay")
    legacy = json.loads(legacy_path.read_text())
    require(legacy["state"] == "succeeded", "legacy source witness is not terminal")
    reports = legacy["result"]
    require(sorted(r["prime"] for r in reports) == sorted(PRIMES), "legacy source witness lacks the three primes")
    for r in reports:
        require(r["passed"] and r["job"]["group_index"] == whole["group"], "legacy source group differs")
        for existing, new in (
            ("source_group_sha256", "source_group_sha256"),
            ("pbw_plan_sha256", "source_pbw_plan_sha256"),
            ("source_terms_sha256", "source_sha256_by_lane"),
            ("raw_terms_per_column", "raw_terms_by_lane"),
            ("total_words", "word_count_total"),
        ):
            require(r[existing] == whole[new], f"legacy source {existing} differs")
    return {
        "schema": "11d-primal-cubic-stream-replay-receipt-v1",
        "coverage_group": whole["group"],
        "coverage_words": cursor,
        "ordinals": whole["ordinals"],
        "canonical_raw_terms": raw,
        "matched_gaussian_residues": int(expected.size // 2),
        "matched_nonzero_gaussian_residues": whole["nonzero"],
        "primes": PRIMES,
        "cubic_plan_sha256": whole["plan_sha256"],
        "whole_rows_sha256": whole["rows_sha256"],
        "whole_report_sha256": hashlib.sha256(whole_path.read_bytes()).hexdigest(),
        "shard_report_sha256": {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in paths},
        "legacy_terminal_sha256": hashlib.sha256(legacy_path.read_bytes()).hexdigest(),
        "source_group_sha256": whole["source_group_sha256"],
        "source_terms_sha256_by_lane": whole["source_sha256_by_lane"],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("whole", type=Path)
    parser.add_argument("shards", type=Path)
    parser.add_argument("legacy_status", type=Path)
    args = parser.parse_args()
    print(json.dumps(check(args.whole, args.shards, args.legacy_status), sort_keys=True, indent=2))
