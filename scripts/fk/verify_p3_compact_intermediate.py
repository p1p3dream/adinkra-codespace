#!/usr/bin/env python3
"""Compare two live-owner snapshots of the first intermediate commit."""

import argparse
import hashlib
import json
from pathlib import Path


def read(root, group, word):
    receipt = json.loads((root / "snapshot-receipt.json").read_bytes())
    assert receipt["group"] == group and receipt["next_word"] == word
    raw = (root / "jobs" / f"p3-g{group}-mp012" / "checkpoint.json").read_bytes()
    assert hashlib.sha256(raw).hexdigest() == receipt["checkpoint_sha256"]
    checkpoint = json.loads(raw)
    assert checkpoint["state"] == "running" and checkpoint["bundle_sha256"] == receipt["checkpoint_bundle_sha256"]
    assert checkpoint["checkpoint_generation"] == checkpoint["next_word_ordinal"] == word
    assert checkpoint["next_batch_ordinal"] == receipt["next_batch"]
    fields = {}
    for state in checkpoint["primes"]:
        assert state["next_word_ordinal"] == word
        assert state["next_batch_ordinal"] == state["p2_batches_folded"] == state["p3_batches_completed"] == receipt["next_batch"]
        for item in state["artifacts"]:
            path = item["relative_path"]
            assert hashlib.sha256((root / path).read_bytes()).hexdigest() == item["artifact_sha256"]
            fields[path] = item["artifact_sha256"]
        for key in ("kernel_milliseconds", "updated_unix_ms", "device_high_water_bytes", "device_resident_bytes"):
            state.pop(key)
    assert fields == receipt["artifact_sha256"]
    assert len(fields) == len(receipt["columns"]) * 3
    return receipt, checkpoint["primes"]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("baseline", type=Path)
    p.add_argument("compact", type=Path)
    p.add_argument("group", type=int)
    p.add_argument("word", type=int)
    args = p.parse_args()
    ref, baseline = read(args.baseline, args.group, args.word)
    new, compact = read(args.compact, args.group, args.word)
    assert ref["source_pid"] != new["source_pid"]
    assert ref["source_executable_sha256"] == new["source_executable_sha256"]
    assert baseline == compact, "intermediate algebraic checkpoint differs"
    print(json.dumps({
        "schema": "11d-canonical-p3-compact-leading-intermediate-v1",
        "group": args.group, "word": args.word, "batch": ref["next_batch"],
        "source_executable_sha256": ref["source_executable_sha256"],
        "baseline_checkpoint_sha256": ref["checkpoint_sha256"],
        "compact_checkpoint_sha256": new["checkpoint_sha256"],
        "all_algebraic_checkpoint_fields_identical": True,
        "byte_identical_cubic_artifacts": ref["artifact_sha256"],
    }, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
