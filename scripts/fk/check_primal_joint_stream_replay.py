#!/usr/bin/env python3
"""Independently authenticate joint leading/cubic GPU output against both parents."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from check_primal_cubic_stream_replay import PRIMES, load_shard, require
from export_primal_p2_rank_rows import row_digest

COMMON = (
    "group", "word_start", "word_end_exclusive", "word_count_total", "source_group_sha256",
    "source_pbw_plan_sha256", "source_sha256_by_lane", "raw_terms_by_lane", "ordinals",
)


def check(leading_path, cubic_path, old_cubic, checkpoint_path, status_path):
    leading, observed_lead = load_shard(leading_path, "leading")
    cubic, observed_cubic = load_shard(cubic_path)
    old_cubic, reference_cubic = load_shard(old_cubic)
    require(all(leading[k] == cubic[k] == old_cubic[k] for k in COMMON), "joint source trace changed")
    require(cubic["plan_sha256"] == old_cubic["plan_sha256"], "cubic plan changed")
    require(np.array_equal(observed_cubic, reference_cubic), "cubic rows differ from standalone GPU")
    require(leading["word_start"] == 0 and leading["word_end_exclusive"] == leading["word_count_total"],
            "joint witness must be a full source group")
    checkpoint = json.loads(checkpoint_path.read_text())
    status = json.loads(status_path.read_text())
    require(status["state"] == "succeeded" and checkpoint["state"] == "artifact_published", "missing terminal state")
    require(checkpoint["group_index"] == leading["group"] and checkpoint["next_word_ordinal"] == leading["word_count_total"],
            "wrong terminal group")
    for slot, p in enumerate(PRIMES):
        report = next(r for r in status["result"] if r["prime"] == p)
        state = next(st for st in checkpoint["primes"] if st["prime"] == p)
        require(report["passed"] and report["job"]["group_index"] == leading["group"], "priority run failed")
        require(report["source_terms_sha256"] == leading["source_sha256_by_lane"]
                and report["source_group_sha256"] == leading["source_group_sha256"]
                and report["pbw_plan_sha256"] == leading["source_pbw_plan_sha256"]
                and report["raw_terms_per_column"] == leading["raw_terms_by_lane"]
                and report["completed_words"] == leading["word_count_total"], "leading source witness changed")
        for lane, ordinal in enumerate(leading["ordinals"]):
            original = np.array([(v["real"], v["imaginary"]) for v in state["p2_rows"][lane]], dtype="<u4")
            require(row_digest(p, ordinal, original.tobytes()) == report["p2_rows_sha256"][lane],
                    "archived leading rows fail authentication")
            require(np.array_equal(original, observed_lead[slot, lane]), "new leading kernel changed a row")
    return {
        "schema": "11d-primal-joint-hook-gpu-replay-v1",
        "group": leading["group"],
        "ordinals": leading["ordinals"],
        "primes": PRIMES,
        "source_term_counts": leading["raw_terms_by_lane"],
        "source_hashes": leading["source_sha256_by_lane"],
        "words": leading["word_count_total"],
        "leading_gaussians_matched": int(observed_lead.size // 2),
        "cubic_gaussians_matched": int(observed_cubic.size // 2),
        "leading_nonzero": leading["nonzero"],
        "cubic_nonzero": cubic["nonzero"],
        "leading_rows_sha256": leading["rows_sha256"],
        "cubic_rows_sha256": cubic["rows_sha256"],
        "leading_plan_sha256": leading["plan_sha256"],
        "cubic_plan_sha256": cubic["plan_sha256"],
        "legacy_status_sha256": hashlib.sha256(status_path.read_bytes()).hexdigest(),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("leading", type=Path)
    parser.add_argument("cubic", type=Path)
    parser.add_argument("cubic_reference", type=Path)
    parser.add_argument("leading_checkpoint", type=Path)
    parser.add_argument("leading_status", type=Path)
    args = parser.parse_args()
    print(json.dumps(check(args.leading, args.cubic, args.cubic_reference, args.leading_checkpoint,
                           args.leading_status), sort_keys=True, indent=2))
