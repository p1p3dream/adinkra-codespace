#!/usr/bin/env python3
"""Locate candidate reusable payloads for all grade-six dressed sources."""

import hashlib
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
INVENTORY = BASE / "actual-image-curvature-fourform-grade6-regular-hom-inventory-v1.json"
OUT = BASE / "actual-image-curvature-fourform-grade6-payload-availability-v1.json"


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def manifest_entries(path):
    report = json.loads(path.read_text())
    if not report.get("passed"):
        return []
    entries = []
    for item in report.get("entries", []) + report.get("ordered_columns", []):
        if not isinstance(item, dict):
            continue
        theta = item.get("theta", item.get("theta_degree"))
        irrep = item.get("irrep", item.get("spin11_type"))
        q = item.get("q", item.get("momentum_degree"))
        power = item.get("s_power")
        copy = item.get("copy")
        if copy is None:
            match = re.search(r"copy(\d+)", item.get("name", ""))
            copy = int(match.group(1)) if match else None
        payload = item.get("payload")
        digest = item.get("payload_sha256")
        if (None in (theta, irrep, q, power, copy) or
                not isinstance(payload, str) or
                not isinstance(digest, str)):
            continue
        source_path = ROOT / payload
        if not source_path.is_file() or sha(source_path) != digest:
            continue
        entries.append({
            "theta": theta, "irrep": irrep, "copy": copy,
            "primitive_q": q - 2 * power,
            "manifest_s_power": power,
            "payload": payload,
            "payload_sha256": digest,
            "manifest": str(path.relative_to(ROOT)),
            "manifest_sha256": sha(path),
            "payload_bytes": source_path.stat().st_size,
        })
    return entries


def main():
    assert not OUT.exists()
    inventory = json.loads(INVENTORY.read_text())
    assert inventory["passed"]
    candidates = {}
    for path in sorted(BASE.glob("*source-manifest*.json")):
        if path == OUT:
            continue
        for entry in manifest_entries(path):
            key = (entry["theta"], entry["irrep"], entry["copy"],
                   entry["primitive_q"])
            candidates.setdefault(key, []).append(entry)
    channels = []
    dressed_found = primitive_missing = 0
    for row in inventory["complete_irrep_rows"]:
        for copy in range(1, row["hom_multiplicity"] + 1):
            key = (row["theta"], row["irrep"], copy,
                   row["primitive_momentum_degree"])
            options = candidates.get(key, [])
            options.sort(key=lambda item: (
                item["manifest_s_power"], item["payload_bytes"],
                item["manifest"]))
            if row["s_power"]:
                assert options, key
                dressed_found += 1
            else:
                assert not options, key
                primitive_missing += 1
            channels.append({
                "theta": row["theta"],
                "irrep": row["irrep"],
                "copy": copy,
                "q": row["momentum_degree"],
                "s_power": row["s_power"],
                "primitive_q": row["primitive_momentum_degree"],
                "candidate_reuse": options[0] if options else None,
                "candidate_count": len(options),
            })
    assert len(channels) == 56
    assert dressed_found == 38 and primitive_missing == 18
    report = {
        "schema": "p06-grade6-payload-availability-v1",
        "passed": True,
        "source_channels": 56,
        "dressed_channels_with_hash_verified_candidate_payload": dressed_found,
        "new_primitive_channels_without_existing_candidate": primitive_missing,
        "channels": channels,
        "inventory_sha256": sha(INVENTORY),
        "script_sha256": sha(Path(__file__)),
        "scope": "Metadata and byte-hash census only. All 38 s-dressed grade-six channels have an existing same-theta, same-irrep, same-copy, same-primitive-q payload candidate; the 18 primitive grade-six channels need new exports. This does not certify cyclic phase, field-s normalization, copy alignment, payload reuse semantics, GPU i64 bounds, selector rank or source-zero exclusion.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), dressed_found, primitive_missing)


if __name__ == "__main__":
    main()
