#!/usr/bin/env python3
"""Verify durable base/optimized CUDA parity on both late canonical tranches."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import struct

from audit_canonical_primal_p3_publication import P3, PRIMES, ROW_COUNT_2, ROW_COUNT_3

GROUPS = {32: [53, 54], 36: [62]}


def digest(b):
    return sha256(b).hexdigest()


def verify_leg(folder, group, fast, expected):
    job = f"p3-g{group}-mp012"
    j = folder / "jobs" / job
    raw = (j / "checkpoint.json").read_bytes()
    cp = json.loads(raw)
    manifest = (folder / "p3-production-manifest.json").read_bytes()
    assert json.loads(manifest)["manifest_sha256"] == cp["manifest_sha256"]
    assert cp["bundle_id"] == job and cp["group_index"] == group and cp["state"] == "running"
    assert cp["next_word_ordinal"] == cp["checkpoint_generation"] == 2
    assert cp["next_batch_ordinal"] > 0
    events = [json.loads(s) for s in (j / "events.jsonl").read_text().splitlines()]
    start, = [x for x in events if x["event"] == "bundle_start"]
    commits = [x for x in events if x["event"] == "bundle_word_checkpoint"]
    terminal, = [x for x in events if x["event"] == "terminal"]
    assert start["resume_word_ordinal"] == 0 and bool(start["compact_leading"]) == fast
    assert [x["next_word_ordinal"] for x in commits] == [1, 2]
    assert commits[-1]["bundle_sha256"] == cp["bundle_sha256"]
    assert commits[-1]["next_batch_ordinal"] == cp["next_batch_ordinal"]
    assert terminal["error"] == "intentional p3 three-prime stop after durable checkpoint"
    assert int((folder / "worker.exit").read_text()) != 0
    for x in commits:
        assert bool(x["compact_leading"]) == fast
        compact = x["compact_leading_resident_bytes"]
        assert (compact > 0) == fast
        assert fast == (x["p2_resident_bytes_by_prime"] == [0]*3)
        assert x["p3_resident_bytes"]+sum(x["p2_resident_bytes_by_prime"])+compact == x["aggregate_device_resident_bytes"]
        assert x["aggregate_device_resident_bytes"] <= x["aggregate_device_high_water_bytes"] <= x["aggregate_device_cap_bytes"]
    lane_states, files = [], []
    for i, row in enumerate(cp["primes"]):
        prime = PRIMES[i]
        assert row["prime"] == prime and row["job"] == {"group_index": group, "prime_index": i}
        assert row["next_word_ordinal"] == row["checkpoint_generation"] == 2
        assert row["next_batch_ordinal"] == row["p2_batches_folded"] == row["p3_batches_completed"] == cp["next_batch_ordinal"]
        assert [a["global_ordinal"] for a in row["artifacts"]] == expected
        assert len(row["p2_rows"]) == len(expected)
        assert all(len(x) == ROW_COUNT_2 for x in row["p2_rows"])
        assert all(0 <= z < prime for lane in row["p2_rows"] for x in lane for z in x.values())
        for a in row["artifacts"]:
            c = a["global_ordinal"]
            rel = Path("jobs") / f"p3-g{group}-p{i}" / "partial" / f"generation-00000002-c{c}.adfxp3"
            assert Path(a["relative_path"]) == rel
            data = (folder / rel).read_bytes()
            assert digest(data) == a["artifact_sha256"]
            assert len(data) == 156+8*ROW_COUNT_3 and data[:8] == b"ADFXP3P1"
            assert struct.unpack_from("<IIIQ", data, 8) == (prime, c, ROW_COUNT_3, a["expanded_contributions"])
            plan = data[28:92]
            assert plan.decode("ascii") == row["flat_plan_sha256"]
            payload = data[156:]
            assert all(z < prime for (z,) in struct.iter_unpack("<I", payload))
            prefix = struct.pack("<IQQ", prime, c, ROW_COUNT_3)
            assert digest(P3 + prefix + payload) == a["column_semantic_sha256"]
            assert digest(P3 + prefix + struct.pack("<Q", a["expanded_contributions"]) + plan + payload) == data[92:156].decode("ascii")
            files.append(a["artifact_sha256"])
        lane_states.append({k: v for k, v in row.items() if k not in {
            "kernel_milliseconds", "device_high_water_bytes", "device_resident_bytes", "updated_unix_ms",
        }})
    assert len(cp["primes"]) == len(lane_states) == 3
    semantic = {k: v for k, v in cp.items() if k not in {"primes", "bundle_sha256", "updated_unix_ms"}}
    semantic["primes"] = lane_states
    summary = {
        "checkpoint_sha256": digest(raw), "semantic_checkpoint_sha256": digest(json.dumps(semantic, sort_keys=True).encode()),
        "manifest_file_sha256": digest(manifest), "cubic_artifact_sha256": files,
        "embedded_quadratic_rows": 3*len(expected)*ROW_COUNT_2,
        "total_words_in_bank": start["total_words"],
        "batch_cursors": [x["next_batch_ordinal"] for x in commits],
        "new_raw_terms": sum(cp["primes"][0]["raw_terms_per_column"]),
        "wall_s": terminal["elapsed_seconds"],
        "between_checkpoints_s": (commits[-1]["timestamp_unix_ms"]-commits[0]["timestamp_unix_ms"])/1000,
        "new_cubic_device_s": cp["primes"][0]["kernel_milliseconds"]/1000,
        "resident_peak_bytes": max(x["aggregate_device_high_water_bytes"] for x in commits),
    }
    assert summary["new_raw_terms"] > 0
    return summary


def main():
    a = argparse.ArgumentParser(description=__doc__)
    a.add_argument("root", type=Path)
    z = a.parse_args()
    info = {}
    assert (z.root / "finished_utc").is_file()
    for group, columns in GROUPS.items():
        c = [verify_leg(z.root / f"group-{group}" / str(i), group, bool(i), columns) for i in (0, 1)]
        for key in ("batch_cursors", "semantic_checkpoint_sha256", "manifest_file_sha256", "cubic_artifact_sha256",
                    "total_words_in_bank", "embedded_quadratic_rows", "new_raw_terms"):
            assert c[0][key] == c[1][key]
        info[group] = {"ordinals": columns, "base": c[0], "compact_native": c[1]}
    print(json.dumps({
        "schema": "11d-canonical-two-tail-bank-compact-and-native-parity-v1", "groups": info,
        "scope": "Two cold words in each tail tranche, not a full group or isolated throughput test.",
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
