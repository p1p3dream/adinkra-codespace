#!/usr/bin/env python3
"""Verify a three-prime fused leading shard against two exact checkpoints."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from check_primal_cubic_stream_replay import LEADING_ROWS, PRIMES, load_shard, require
from compare_p3_fast_raw_accounting import read


def digest(data):
    return hashlib.sha256(data).hexdigest()


def rows(column):
    require(len(column) == LEADING_ROWS, "incorrect checkpoint row count")
    return np.asarray([(v["real"], v["imaginary"]) for v in column], dtype=np.int64)


def compare(shard_path, snapshot, resumed, parity_path, case="fast_native"):
    shard, fused = load_shard(shard_path, "leading")
    job = Path("jobs") / f"p3-g{shard['group']}-mp012"
    start_raw = (snapshot / job / "checkpoint.json").read_bytes()
    end_raw = (resumed / job / "checkpoint.json").read_bytes()
    start, end = map(json.loads, (start_raw, end_raw))
    parity_raw = parity_path.read_bytes()
    parity = json.loads(parity_raw)
    width = len(shard["ordinals"])
    require(shard["group"] == start["group_index"] == end["group_index"] == parity["group"],
            "checkpoint group differs")
    require(shard["ordinals"] == parity["columns"], "checkpoint columns differ")
    require(parity["common_start_sha256"] == digest(start_raw), "start checkpoint not authenticated")
    require(parity["all_lane_hash_counts_and_artifact_bytes_match"], "reference did not pass parity")
    result = read(resumed, job, start, shard["word_end_exclusive"] - shard["word_start"], False)
    require(json.loads(json.dumps(result)) == parity["cases"][case],
            "end checkpoint differs from sealed resume")
    require(result["checkpoint_sha256"] == digest(end_raw), "end checkpoint changed")
    require((shard["word_start"], shard["word_end_exclusive"]) ==
            (start["next_word_ordinal"], end["next_word_ordinal"]) ==
            (parity["word_before"], parity["word_after"]), "wrong shard interval")
    require(shard["union_batches"] == result["new_batches"], "union batch delta differs")
    require(len(start["primes"]) == len(end["primes"]) == len(PRIMES), "wrong prime count")
    for slot, (a, b, p) in enumerate(zip(start["primes"], end["primes"], PRIMES, strict=True)):
        require(a["prime"] == b["prime"] == p, "wrong prime order in checkpoint")
        require(a["source_group_sha256"] == b["source_group_sha256"] == shard["source_group_sha256"],
                "wrong source group hash")
        require(a["pbw_plan_sha256"] == b["pbw_plan_sha256"] == shard["source_pbw_plan_sha256"],
                "wrong PBW plan hash")
        require(a["total_words"] == b["total_words"] == shard["word_count_total"], "wrong plan endpoint")
        require([x["global_ordinal"] for x in a["artifacts"]] ==
                [x["global_ordinal"] for x in b["artifacts"]] == shard["ordinals"],
                "wrong checkpoint lane order")
        require([n - m for m, n in zip(a["raw_terms_per_column"], b["raw_terms_per_column"], strict=True)]
                == shard["raw_terms_by_lane"], "raw source counts differ")
        require(len(a["p2_rows"]) == len(b["p2_rows"]) == width, "wrong checkpoint width")
        for lane in range(width):
            before, after = rows(a["p2_rows"][lane]), rows(b["p2_rows"][lane])
            require(((0 <= before) & (before < p) & (0 <= after) & (after < p)).all(),
                    "noncanonical checkpoint coefficient")
            require(np.array_equal((after - before) % p, fused[slot, lane]),
                    f"canonical leading delta differs: prime {p}, lane {lane}")
            require(np.array_equal((before + fused[slot, lane]) % p, after),
                    f"canonical leading resume differs: prime {p}, lane {lane}")
    timing = {k: v for k, v in shard.items()
              if (k.endswith("_milliseconds") or k.endswith("_ms")) and isinstance(v, (int, float))}
    return {
        "schema": "11d-fused-leading-canonical-checkpoint-delta-v1",
        "group": shard["group"], "columns": shard["ordinals"], "primes": PRIMES,
        "word_range": [shard["word_start"], shard["word_end_exclusive"]],
        "leading_gaussian_cells_matched": fused.size // 2,
        "nonzero_leading_gaussian_cells": shard["nonzero"],
        "raw_terms_by_lane": shard["raw_terms_by_lane"],
        "union_batches": shard["union_batches"],
        "shard_source_sha256_by_lane": shard["source_sha256_by_lane"],
        "shard_report_sha256": digest(shard_path.read_bytes()),
        "shard_rows_sha256": shard["rows_sha256"],
        "start_checkpoint_sha256": digest(start_raw),
        "end_checkpoint_sha256": digest(end_raw),
        "native_resume_parity_sha256": digest(parity_raw),
        "native_resume_parity_case": case,
        "timing": timing,
        "scope": "Authenticated source identity and counts, exact field deltas in all lanes, "
                 "and host reconstruction of the next checkpoint rows. The shard transcript "
                 "digest starts at this range and is not the canonical cumulative digest.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("shard", type=Path)
    parser.add_argument("snapshot", type=Path)
    parser.add_argument("resumed", type=Path)
    parser.add_argument("parity", type=Path)
    parser.add_argument("--case", default="fast_native")
    args = parser.parse_args()
    print(json.dumps(compare(args.shard, args.snapshot, args.resumed, args.parity, args.case),
                     sort_keys=True, indent=2))
