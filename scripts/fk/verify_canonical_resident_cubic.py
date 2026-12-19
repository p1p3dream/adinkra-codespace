#!/usr/bin/env python3
"""Bind the resident complete Weyl cubic sketch to exact expanded controls."""

import argparse
import hashlib
import json
from pathlib import Path
import struct


PLAN = "75258fc7efe409f86fac83ba2939f2d9c0d690245ac3ff43002426a5719f0be6"
PLAN_ENTRIES = 7_981_056
PRIMES = [1_073_741_783, 1_073_741_723, 1_073_741_719]
ROWS = 109_824
TELEMETRY = {
    "cuda_kernel_ms", "wall_ms", "source_setup_ms", "source_traversal_ms",
    "cuda_lowering_ms_all_lanes", "union_batches", "union_keys_total",
    "resident_terminal_components_by_lane", "resident_leading_hook",
    "resident_cubic_hook", "resident_quartic_hook", "canonical_resident_cubic_hook",
    "canonical_cubic_block_hook",
}


def require(condition, why):
    if not condition:
        raise ValueError(why)


def load(path):
    metadata_bytes = path.read_bytes()
    metadata = json.loads(metadata_bytes)
    rows = path.with_suffix(".rows").read_bytes()
    require(metadata["rows_sha256"] == hashlib.sha256(rows).hexdigest(), "row checksum mismatch")
    return metadata, rows, hashlib.sha256(metadata_bytes).hexdigest()


def compare(expanded, resident, anchor, same_build, block):
    a, x, sha_a = load(expanded)
    b, y, sha_b = load(resident)
    require(b.get("canonical_resident_cubic_hook") is True and
            not a.get("canonical_resident_cubic_hook"), "unexpected execution mode")
    require(bool(b.get("canonical_cubic_block_hook")) == block and
            not a.get("canonical_cubic_block_hook"), "unexpected block dispatch")
    require(b["resident_cubic_hook"] and not a["resident_cubic_hook"], "resident dispatch mismatch")
    require(not b["resident_leading_hook"] and not b["resident_quartic_hook"], "wrong band")
    require({k: v for k, v in a.items() if k not in TELEMETRY} ==
            {k: v for k, v in b.items() if k not in TELEMETRY}, "algebraic metadata differs")
    require(b["schema"] == "11d-primal-weyl-cubic-pbw-sketch-shard-v1" and
            b["event"] == "cubic_shard_published" and b["plan_sha256"] == PLAN and
            b["source_gauge_profile"] == "first-cartesian-axis" and
            b["physical_x5_readout_sha256"] is None and b["integer_plan_input_scale"] == 1 and
            b["canonical_momentum_pair_projection"] is None and
            b["row_layout"] == "prime-column-row-gaussian-u32-le", "not the canonical cubic profile")
    start, end = b["word_start"], b["word_end_exclusive"]
    width = len(b["ordinals"])
    require(1 <= width <= 3 and b["ordinals"] == b["frozen_group_ordinals"] and
            0 <= start < end == b["next_word"] <= b["word_count_total"] and
            len(b["raw_terms_by_lane"]) == width and all(v > 0 for v in b["raw_terms_by_lane"]),
            "unexpected source coverage")
    require(b["union_batches"] == b["union_keys_total"] == 0 and
            len(b["resident_terminal_components_by_lane"]) == width and
            all(v > 0 for v in b["resident_terminal_components_by_lane"]),
            "resident source telemetry missing")
    require(x == y and b["primes"] == PRIMES and b["rows_per_column"] == ROWS and
            b["active_rows_per_column"] == ROWS and len(y) == len(PRIMES) * width * ROWS * 8,
            "row bytes or shape differ")
    nonzero = 0
    for index, (re, im) in enumerate(struct.iter_unpack("<II", y)):
        prime = PRIMES[index // (width * ROWS)]
        require(re < prime and im < prime, "noncanonical residue")
        nonzero += bool(re or im)
    require(nonzero == b["nonzero"] > 0, "nonzero cell count differs")
    if b["group"] == 0 and start == 0 and end == b["word_count_total"]:
        z = json.loads(anchor.read_bytes())
        require(z["cubic_plan_sha256"] == PLAN and z["whole_rows_sha256"] == b["rows_sha256"] and
                z["source_group_sha256"] == b["source_group_sha256"] and
                z["source_terms_sha256_by_lane"] == b["source_sha256_by_lane"] and
                z["canonical_raw_terms"] == b["raw_terms_by_lane"] and
                z["matched_gaussian_residues"] == len(y) // 8 and
                z["matched_nonzero_gaussian_residues"] == nonzero, "group-zero archive mismatch")
    return {
        "group": b["group"], "ordinals": b["ordinals"], "words": [start, end],
        "whole_group": start == 0 and end == b["word_count_total"],
        "rows_sha256": b["rows_sha256"], "source_sha256_by_lane": b["source_sha256_by_lane"],
        "raw_terms_by_lane": b["raw_terms_by_lane"], "gaussian_cells": len(y) // 8,
        "nonzero": nonzero, "expanded_report_sha256": sha_a, "resident_report_sha256": sha_b,
        "same_build_timing_pair": same_build, "block_kernel": block,
        "wall_ms": [a["wall_ms"], b["wall_ms"]],
        "cuda_ms": [a["cuda_kernel_ms"], b["cuda_kernel_ms"]],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("anchor", type=Path)
    parser.add_argument("--archived", type=Path, nargs=2, action="append", default=[])
    parser.add_argument("--paired", type=Path, nargs=2, action="append", default=[])
    parser.add_argument("--block-paired", type=Path, nargs=2, action="append", default=[])
    args = parser.parse_args()
    results = [compare(*p, args.anchor, same, block) for pairs, same, block in
               ((args.archived, False, False), (args.paired, True, False),
                (args.block_paired, True, True)) for p in pairs]
    require(results, "no controls supplied")
    with args.output.open("x", encoding="utf-8") as output:
        json.dump({"schema": "11d-canonical-resident-complete-cubic-replay-v1",
                   "plan_sha256": PLAN, "common_plan_entries": PLAN_ENTRIES,
                   "replays": results}, output, indent=2, sort_keys=True)
        output.write("\n")


if __name__ == "__main__":
    main()
