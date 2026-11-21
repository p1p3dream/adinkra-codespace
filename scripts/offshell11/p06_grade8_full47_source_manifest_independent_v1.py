#!/usr/bin/env python3
"""Independent exact census of the complete grade-eight cyclic source payloads."""
from __future__ import annotations

from collections import defaultdict
import hashlib
import json
from pathlib import Path
import struct


ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
MANIFEST = P06 / "actual-image-curvature-fourform-grade8-full47-source-manifest-v1.json"
INVENTORY = P06 / "actual-image-curvature-fourform-grade8-regular-hom-inventory-v1.json"
AVAILABILITY = P06 / "actual-image-curvature-fourform-grade8-payload-availability-v1.json"
REUSE = P06 / "actual-image-curvature-fourform-grade8-dressed-cyclic-reuse-audit-v1.json"
FIELD = P06 / "actual-image-curvature-fourform-grade8-field-s-normalization-independent-v1.json"
OUT = P06 / "actual-image-curvature-fourform-grade8-full47-source-manifest-independent-v1.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_payload(path: Path, degree: int) -> tuple[int, int, int, int, str]:
    data = path.read_bytes()
    assert data[:8] == b"P06PSGH1"
    count, = struct.unpack_from("<I", data, 8)
    assert count > 0 and len(data) == 12 + 12 * count
    total = maximum = 0
    previous = -1
    for pos in range(12, len(data), 12):
        mask, value = struct.unpack_from("<Iq", data, pos)
        assert mask > previous and mask.bit_count() == degree and value
        previous = mask
        total += abs(value)
        maximum = max(maximum, abs(value))
    return count, total, maximum, len(data), hashlib.sha256(data).hexdigest()


def main() -> None:
    assert not OUT.exists()
    source = json.loads(MANIFEST.read_text())
    inventory = json.loads(INVENTORY.read_text())
    availability = json.loads(AVAILABILITY.read_text())
    reuse = json.loads(REUSE.read_text())
    field = json.loads(FIELD.read_text())
    assert all(x["passed"] for x in (source, inventory, availability, reuse, field))
    assert source["complete_source_channels"] == 47
    assert source["new_primitive"] == 18 and source["dressed_reuse"] == 29
    assert len(source["entries"]) == 47
    assert field["abstract_channels"] == 47

    expected_labels = []
    for row in inventory["complete_irrep_rows"]:
        for copy in range(1, row["hom_multiplicity"] + 1):
            expected_labels.append((row["theta"], row["irrep"], copy,
                                    row["momentum_degree"], row["primitive_momentum_degree"],
                                    row["s_power"]))
    actual_labels = [(e["theta"], e["irrep"], e["copy"], e["q"],
                      e["primitive_q"], e["s_power"]) for e in source["entries"]]
    assert len(expected_labels) == 47 and actual_labels == expected_labels
    assert len(set(actual_labels)) == 47

    known_dressed = {}
    for row in availability["entries"]:
        if row["s_power"] and row["status"] == "cyclic_candidate":
            known_dressed[row["theta"], row["irrep"], row["copy"]] = row["payload"]
    for row in reuse["records"]:
        known_dressed[row["theta"], row["irrep"], row["copy"]] = row["cyclic_payload"]
    assert len(known_dressed) == 29

    stats = defaultdict(lambda: {"channels": 0, "terms": 0, "bytes": 0})
    stage_bindings = {}
    for q in range(2, 7):
        path = P06 / f"actual-image-curvature-fourform-grade8-q{q}-primitive-longitudinal-stage-v1.json"
        stage = json.loads(path.read_text())
        assert stage["passed"]
        stage_bindings[str(path.relative_to(ROOT))] = sha(path)
    independent_bindings = {}
    for q in (2, 3, 4, 5, 6):
        if q in (2, 3):
            name = "actual-image-curvature-fourform-grade8-q2-q3-longitudinal-independent-v1.json"
        else:
            name = f"actual-image-curvature-fourform-grade8-q{q}-longitudinal-independent-v1.json"
        path = P06 / name
        audit = json.loads(path.read_text())
        assert audit["passed"]
        independent_bindings[str(path.relative_to(ROOT))] = sha(path)

    rows = []
    for entry in source["entries"]:
        theta, q, power, primitive = (entry[k] for k in
                                     ("theta", "q", "s_power", "primitive_q"))
        assert theta == 8 + 2 * q
        assert primitive == q - 2 * power and primitive > 0
        assert entry["formal_degree"] == 32 - theta
        expected_class = "new_primitive" if power == 0 else "dressed_reuse"
        assert entry["source_class"] == expected_class
        path = ROOT / entry["payload"]
        assert path.resolve().is_relative_to(P06.resolve())
        count, absolute_sum, maximum, byte_count, digest = read_payload(path, 32 - theta)
        assert entry["terms"] == count and entry["absolute_sum"] == absolute_sum
        assert entry["max_abs"] == maximum and entry["bytes"] == byte_count
        assert entry["payload_sha256"] == digest
        bound = 14400 * absolute_sum
        assert entry["conditional_membership_i64_bound_14400"] == bound
        assert bound < 2**63
        assert source["input_sha256"][entry["payload"]] == digest
        if power:
            assert entry["payload"] == known_dressed[theta, entry["irrep"], entry["copy"]]
        item = stats[str(q)]
        item["channels"] += 1
        item["terms"] += count
        item["bytes"] += byte_count
        rows.append([entry["payload"], digest, count, absolute_sum, maximum])

    assert dict(stats) == source["per_q"]
    assert sum(row[2] for row in rows) == sum(v["terms"] for v in source["per_q"].values())
    assert sum(row[3] for row in rows) * 14400 < 47 * 2**63
    assert sum(row[2] * 12 + 12 for row in rows) == source["total_source_bytes"]
    assert max(row[2] for row in rows) == source["max_source_terms"]
    assert max(row[3] * 14400 for row in rows) == source["max_conditional_membership_i64_bound_14400"]
    for name, digest in source["input_sha256"].items():
        assert sha(ROOT / name) == digest

    report = {
        "schema": "p06-grade8-full47-source-manifest-independent-v1",
        "passed": True,
        "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in
                         (MANIFEST, INVENTORY, AVAILABILITY, REUSE, FIELD)},
        "stage_sha256": stage_bindings,
        "independent_stage_sha256": independent_bindings,
        "complete_channel_count": 47,
        "primitive_count": 18,
        "dressed_count": 29,
        "payload_ordered_hash_count": len(rows),
        "per_q": dict(stats),
        "total_source_bytes": source["total_source_bytes"],
        "max_source_terms": source["max_source_terms"],
        "max_conditional_membership_i64_bound_14400": source["max_conditional_membership_i64_bound_14400"],
        "scope": "Exact source-only audit of all47 cyclic payload order, source labels, "
                 "dressed lineage, per-channel masks, hashes, and conditional i64 bounds. "
                 "No GPU C/Fhat rank, complete physical image, or selector result.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))


if __name__ == "__main__":
    main()
