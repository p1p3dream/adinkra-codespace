#!/usr/bin/env python3
"""Seal a fresh exact legacy/checkpoint replay and the matched optimization test."""

import argparse
import json
from pathlib import Path

from compare_p3_fast_raw_accounting import read, sha


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    a = p.parse_args()
    r = a.root
    assert (r / "finished_utc").is_file()
    auth = json.loads((r / "snapshot" / "snapshot-receipt.json").read_bytes())
    group = auth["group"]
    job = Path("jobs") / f"p3-g{group}-mp012"
    raw = (r / "snapshot" / job / "checkpoint.json").read_bytes()
    before = json.loads(raw)
    assert sha(raw) == auth["checkpoint_sha256"]
    assert before["next_word_ordinal"] == auth["next_word"]
    assert before["next_batch_ordinal"] == auth["next_batch"]
    assert len(auth["source_identity"]["locks"]) == 3
    assert auth["source_executable_sha256"] == (r / "legacy.sha256").read_text().split()[0]
    for rel, pin in auth["artifact_sha256"].items():
        assert sha((r / "snapshot" / rel).read_bytes()) == pin
    result = {}
    ignore = {"kernel_milliseconds", "device_high_water_bytes", "device_resident_bytes",
              "updated_unix_ms", "device_hard_cap_bytes"}
    for name in ("legacy", "optimized", "default"):
        row = read(r / name, job, before, 2, False)
        data = json.loads((r / name / job / "checkpoint.json").read_bytes())
        x = {k: v for k, v in data.items() if k not in ("primes", "bundle_sha256", "updated_unix_ms")}
        x["primes"] = [{k: v for k, v in f.items() if k not in ignore} for f in data["primes"]]
        row["semantic_complete_checkpoint_sha256"] = sha(json.dumps(x, sort_keys=True).encode())
        events = [json.loads(s) for s in (r / name / job / "events.jsonl").read_text().splitlines()]
        commits = [e for e in events if e["event"] == "bundle_word_checkpoint"]
        assert len(commits) == 2 and all(bool(e.get("compact_leading", False)) == (name == "optimized") for e in commits)
        row["word_compute_and_checkpoint_seconds"] = (
            sum(e["word_compute_ms"]+e["checkpoint_ms"] for e in commits)/1000
            if all("word_compute_ms" in e and "checkpoint_ms" in e for e in commits) else None
        )
        row["cubic_bytes"] = sum(a[-1] for a in row["artifact_hashes"])
        result[name] = row
    for k in ("semantic_complete_checkpoint_sha256", "durable_batch_cursors", "new_raw_terms",
              "new_batches", "artifact_hashes"):
        assert result["legacy"][k] == result["optimized"][k] == result["default"][k], k
    print(json.dumps({
        "schema": "11d-current-live-origin-compact-native-legacy-resume-parity-v1",
        "group": group, "columns": auth["columns"], "word_before": auth["next_word"],
        "word_after": auth["next_word"]+2,
        "authenticated_live_source": auth, "cases": result,
        "scope": "All three replays retained identical algebraic outputs. No live worker was restarted "
                 "or signaled. Timings on a shared GPU are not whole-group forecasts.",
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
