#!/usr/bin/env python3
"""Check bitwise equality across a three-prime production checkpoint replay."""
import hashlib
import json
from pathlib import Path
import re
import sys


def sha(data):
    return hashlib.sha256(data).hexdigest()


job = Path("jobs/p3-g20-mp012")
root = Path(sys.argv[1])
paths = ["snapshot", "old", *(sys.argv[2:] or ["compact", "wide"])]

lanes = {}
control = None
cases = {}
keep = (
    "prime", "p2_rows", "p2_batches_folded", "p3_batches_completed",
    "source_hashers", "raw_terms_per_column", "expanded_contributions_per_column",
    "reduced_expanded_contributions_per_column", "source_copies", "group_plan_sha256",
    "flat_plan_sha256", "manifest_sha256", "pbw_plan_sha256", "source_group_sha256",
)
for name in paths:
    base = root / name
    checkpoint_bytes = (base / job / "checkpoint.json").read_bytes()
    checkpoint = json.loads(checkpoint_bytes)
    before = name == "snapshot"
    expected_word, expected_batch = (430, 17492) if before else (432, 17530)
    assert checkpoint["checkpoint_generation"] == checkpoint["next_word_ordinal"] == expected_word
    assert checkpoint["next_batch_ordinal"] == expected_batch
    assert len(checkpoint["primes"]) == 3
    lane_semantics = []
    case_files = []
    cuda = []
    p2_row_counts = []
    for p in checkpoint["primes"]:
        lane = {k: p[k] for k in keep}
        assert p["next_word_ordinal"] == expected_word and p["next_batch_ordinal"] == expected_batch
        assert p["p2_batches_folded"] == p["p3_batches_completed"] == expected_batch
        assert len(p["p2_rows"]) == 2 and all(len(rows) == 25344 for rows in p["p2_rows"])
        p2_row_counts.extend(map(len, p["p2_rows"]))
        assert len(p["artifacts"]) == 2
        lane["artifacts"] = []
        for a in p["artifacts"]:
            raw = (base / a["relative_path"]).read_bytes()
            digest = sha(raw)
            assert raw[:8] == b"ADFXP3P1" and digest == a["artifact_sha256"]
            lane["artifacts"].append({k: v for k, v in a.items() if k != "relative_path"})
            case_files.append(dict(prime=p["prime"], column=a["global_ordinal"],
                                   bytes=len(raw), sha256=digest))
        cuda.append(p["kernel_milliseconds"])
        lane_semantics.append(lane)

    if name == "old":
        control = lane_semantics
    elif not before:
        assert lane_semantics == control, name
    assert len(set(cuda)) == 1, "The fused kernel time is counted once, not once per prime."
    lanes[name] = cuda[0]
    case = dict(checkpoint_file_sha256=sha(checkpoint_bytes),
                checkpoint_bundle_sha256=checkpoint["bundle_sha256"],
                next_word_ordinal=expected_word, next_batch_ordinal=expected_batch,
                p3_files=case_files, p2_rows_per_prime_column=p2_row_counts,
                p2_p3_lane_semantics_sha256=sha(json.dumps(lane_semantics, separators=(",", ":")).encode()))
    if before:
        seed = json.loads((root / "seed.json").read_text())
        case["snapshot_receipt"] = seed
    else:
        events = [json.loads(line) for line in (base / job / "events.jsonl").read_text().splitlines()]
        checkpoints = [row for row in events if row["event"] == "bundle_word_checkpoint"]
        terminal, = [row for row in events if row["event"] == "terminal"]
        assert [r["next_word_ordinal"] for r in checkpoints] == [431, 432]
        assert terminal["error"] == "intentional p3 three-prime stop after durable checkpoint"
        case["elapsed_worker_seconds"] = terminal["elapsed_seconds"]
        case["cuda_event_seconds_between_checkpoints"] = (lanes[name] - lanes["snapshot"])/1000
        case["between_word_commits_seconds"] = (checkpoints[1]["timestamp_unix_ms"] -
                                                 checkpoints[0]["timestamp_unix_ms"])/1000
        policies = re.findall(r"p3_signed_bins width=(\d+) exact_schedule_l1=(\d+)", (base / "run.log").read_text())
        policy = list(set(policies))
        assert len(policy) == (name in {"compact", "wide"})
        if policy:
            width, l1 = map(int, policy[0])
            assert width == (32 if name == "compact" else 64)
            assert l1 < 2**31
            case["policy"] = dict(width=width, exact_schedule_l1=l1)
    cases[name] = case
print(json.dumps(dict(
    schema="adynkra-p3-signed-bins-resumed-canary-v1",
    workload="p^3D^11 canonical group 20, columns 27 and 28, three primes, two resumed words",
    timing_conditions="Main group-20 worker active concurrently on the same GPU; not an isolated speed comparison.",
    exact_replay_equal=True,
    cases=cases,
), indent=2))
