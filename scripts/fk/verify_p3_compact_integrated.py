#!/usr/bin/env python3
"""Verify ABI parity and matched timing of the actual compact producer."""

import argparse
import json
from pathlib import Path
from statistics import mean

from compare_p3_fast_raw_accounting import read, sha


def events(root, job):
    return [json.loads(line) for line in (root / job / "events.jsonl").read_text().splitlines()]


def verify(root, reference_path, reference_case, group, order):
    job = Path("jobs") / f"p3-g{group}-mp012"
    source = (root / "snapshot" / job / "checkpoint.json").read_bytes()
    before = json.loads(source)
    reference_raw = reference_path.read_bytes()
    reference = json.loads(reference_raw)
    assert reference["group"] == before["group_index"] == group
    assert reference["common_start_sha256"] == sha(source)
    assert reference["all_lane_hash_counts_and_artifact_bytes_match"]
    assert before["next_word_ordinal"] == reference["word_before"]
    words = reference["word_after"] - reference["word_before"]
    fields = ("semantic_lane_state_sha256", "artifact_hashes", "durable_batch_cursors",
              "new_raw_terms", "new_batches", "cubic_context_resident_bytes")
    cases = {}
    for name in order:
        compact = name.startswith("fast")
        variant = root / name
        found = read(variant, job, before, words, False)
        for key in fields:
            assert json.loads(json.dumps(found[key])) == reference["cases"][reference_case][key], (name, key)
        harness_events = events(variant, job)
        started, = [x for x in harness_events if x["event"] == "bundle_start"]
        committed = [x for x in harness_events if x["event"] == "bundle_word_checkpoint"]
        assert len(committed) == words
        assert all(x["compact_leading"] is compact for x in [started, *committed])
        assert len({x["compact_leading_resident_bytes"] for x in [started, *committed]}) == 1
        assert bool(started["compact_leading_resident_bytes"]) is compact
        assert all((x["compact_leading_kernel_ms"] > 0) is compact for x in committed)
        found["quadratic_kernel_seconds"] = sum(
            x["word_stage_timings_v1"]["quadratic_device_events_ms"]["contract"] for x in committed
        ) / 1000
        found["word_compute_and_checkpoint_seconds"] = sum(
            x["word_compute_ms"] + x["checkpoint_ms"] for x in committed
        ) / 1000
        found["compact_leading_resident_bytes"] = started["compact_leading_resident_bytes"]
        found["legacy_quadratic_resident_bytes"] = started["p2_budget"]["total_contraction_resident_bytes"]
        assert bool(found["legacy_quadratic_resident_bytes"]) is not compact
        found["event_log_sha256"] = sha((variant / job / "events.jsonl").read_bytes())
        cases[name] = found

    timing = {}
    for key in ("worker_wall_seconds", "word_compute_and_checkpoint_seconds", "quadratic_kernel_seconds"):
        baseline = mean(x[key] for name, x in cases.items() if name.startswith("base"))
        compact = mean(x[key] for name, x in cases.items() if name.startswith("fast"))
        timing[key] = {"baseline": baseline, "compact": compact,
                       "fractional_change": compact / baseline - 1}
    return {
        "schema": "11d-canonical-p3-compact-leading-matched-replay-v1",
        "group": group, "columns": reference["columns"],
        "word_before": reference["word_before"], "word_after": reference["word_after"],
        "common_start_sha256": sha(source), "reference_sha256": sha(reference_raw),
        "reference_case": reference_case, "run_order": order,
        "all_lane_hash_counts_and_artifact_bytes_match": True,
        "cases": cases, "timing": timing,
        "scope": "Shared-device isolated resumed producer runs; excludes any throughput forecast. "
                 "Checkpoint comparison retains all algebraic fields and ignores only recorded "
                 "runtime, residency, and timestamp fields.",
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("reference", type=Path)
    p.add_argument("case")
    p.add_argument("group", type=int)
    p.add_argument("order", nargs="+")
    args = p.parse_args()
    print(json.dumps(verify(args.root, args.reference, args.case, args.group, args.order),
                     sort_keys=True, indent=2))
