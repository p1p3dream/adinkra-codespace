#!/usr/bin/env python3
"""Verify sparse post-hook production routing and an independent batch replay."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from check_primal_cubic_stream_replay import PRIMES, load_shard, require
from check_primal_joint_stream_replay import COMMON


def collect(root):
    result = {}
    for kind in ("leading", "cubic"):
        files = sorted((root / kind).glob(f"{kind}-g*-w*.json"))
        for f in files:
            report, values = load_shard(f, kind, physical_x5=True)
            require(report["word_start"] == 0 and report["word_end_exclusive"] == report["word_count_total"],
                    "pilot report does not cover the complete source group")
            # Sector zero is not part of the resolved highest-X5 row.
            lanes = len(report["ordinals"])
            require(not values.reshape(3, lanes, -1, 2, 32, 2)[:, :, :, 0].any(),
                    "a post-hook X5 response populated an unrelated sector")
            index = (report["group"], kind)
            require(index not in result, "duplicate full source group")
            result[index] = report, values, hashlib.sha256(f.read_bytes()).hexdigest()
    return result


def check(pilot, replay, source_jobs):
    reports = collect(pilot)
    smaller = collect(replay)
    require(set(reports) == {(group, kind) for group in range(3) for kind in ("leading", "cubic")},
            "pilot requires all six products of groups zero through two")
    require(set(smaller) == {(0, kind) for kind in ("leading", "cubic")},
            "control requires the two complete group-zero products")
    catalogs = {}
    measures = {}
    readout = None
    batch_cells = 0
    for group in range(3):
        source = json.loads((source_jobs / f"p3-g{group}-mp012" / "status.json").read_text())
        require(source["state"] == "succeeded" and sorted(r["prime"] for r in source["result"]) == sorted(PRIMES),
                "independent archived source is not complete")
        leading, _, _ = reports[group, "leading"]
        cubic, _, _ = reports[group, "cubic"]
        require(all(leading[k] == cubic[k] for k in COMMON), "source mismatch between Weyl branches")
        for r in source["result"]:
            require(r["passed"] and r["job"]["group_index"] == group, "wrong archived source group")
            for previous, new in (
                ("source_group_sha256", "source_group_sha256"),
                ("pbw_plan_sha256", "source_pbw_plan_sha256"),
                ("source_terms_sha256", "source_sha256_by_lane"),
                ("raw_terms_per_column", "raw_terms_by_lane"),
                ("total_words", "word_count_total"),
            ):
                require(r[previous] == leading[new], f"archived source differs at {previous}")
        for kind in ("leading", "cubic"):
            summary, values, report_digest = reports[group, kind]
            if readout is None:
                readout = summary["physical_x5_readout_sha256"]
            require(readout == summary["physical_x5_readout_sha256"], "mixed post-hook covectors")
            if group == 0:
                r, finer, _ = smaller[group, kind]
                require(all(r[k] == summary[k] for k in COMMON), "finer replay changed source")
                require(r["physical_x5_readout_sha256"] == readout and r["plan_sha256"] == summary["plan_sha256"],
                        "finer replay changed physical plan")
                require(r["union_batches"] != summary["union_batches"], "batch replay did not exercise a new partition")
                require(np.array_equal(values, finer), "physical output changed with batching")
                batch_cells += int(values.size // 2)
            key = f"{group}:{kind}"
            catalogs[key] = {"report_sha256": report_digest, "rows_sha256": summary["rows_sha256"]}
            measures[key] = {"source_terms": summary["raw_terms_by_lane"], "nonzero": summary["nonzero"],
                             "cuda_ms": summary["cuda_kernel_ms"], "wall_ms": summary["wall_ms"]}
    return {
        "schema": "11d-primal-physical-highest-x5-stream-pilot-v1",
        "physical_x5_readout_sha256": readout,
        "groups": [0, 1, 2],
        "batch_replay_gaussian_residues": batch_cells,
        "primes": PRIMES,
        "reports": catalogs,
        "measurements": measures,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pilot", type=Path)
    parser.add_argument("finer_batch_replay", type=Path)
    parser.add_argument("archived_source_jobs", type=Path)
    args = parser.parse_args()
    print(json.dumps(check(args.pilot, args.finer_batch_replay, args.archived_source_jobs),
                     sort_keys=True, indent=2))
