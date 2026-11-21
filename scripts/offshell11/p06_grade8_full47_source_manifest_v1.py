#!/usr/bin/env python3
"""Exact complete47 longitudinal source manifest after staged exports."""

import hashlib
import json
import struct
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
OUT = P06 / "actual-image-curvature-fourform-grade8-full47-source-manifest-v1.json"
INVENTORY = P06 / "actual-image-curvature-fourform-grade8-regular-hom-inventory-v1.json"
AVAILABILITY = P06 / "actual-image-curvature-fourform-grade8-payload-availability-v1.json"
REUSE = P06 / "actual-image-curvature-fourform-grade8-dressed-cyclic-reuse-audit-v1.json"
FIELD = P06 / "actual-image-curvature-fourform-grade8-field-s-normalization-independent-v1.json"
Q1 = P06 / "actual-image-curvature-fourform-grade8-q1-theta10-cyclic-canary-v1.json"
HIGHEST = P06 / "actual-image-curvature-fourform-grade8-source-manifest-independent-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def inspect(path, degree):
    blob = path.read_bytes()
    assert blob[:8] == b"P06PSGH1"
    n = struct.unpack_from("<I", blob, 8)[0]
    assert n > 0 and len(blob) == 12+12*n
    last = -1
    absolute_sum = 0
    maximum = 0
    for offset in range(12, len(blob), 12):
        mask, value = struct.unpack_from("<Iq", blob, offset)
        assert mask > last and mask.bit_count() == degree and value
        last = mask
        absolute_sum += abs(value)
        maximum = max(maximum, abs(value))
    return n, absolute_sum, maximum, len(blob), hashlib.sha256(blob).hexdigest()


def main():
    assert not OUT.exists()
    required = [INVENTORY, AVAILABILITY, REUSE, FIELD, Q1, HIGHEST]
    stages = [P06 / f"actual-image-curvature-fourform-grade8-q{q}-primitive-longitudinal-stage-v1.json"
              for q in range(2, 7)]
    required += stages
    reports = [json.loads(path.read_text()) for path in required]
    assert all(report["passed"] for report in reports)
    inventory, availability, reuse, field, q1, highest = reports[:6]
    assert inventory["complete_strict_regular_source_dimension"] == 47
    assert highest["primitive_highest_count"] == 18
    assert field["abstract_channels"] == 47
    assert reuse["all_cell_records_checked"] == 19_458
    dressed = {}
    for entry in availability["entries"]:
        if entry["s_power"] and entry["status"] == "cyclic_candidate":
            dressed[(entry["theta"], entry["irrep"], entry["copy"])] = ROOT / entry["payload"]
    for entry in reuse["records"]:
        dressed[(entry["theta"], entry["irrep"], entry["copy"])] = ROOT / entry["cyclic_payload"]
    assert len(dressed) == 29
    primitive = {(10, "00100", 1): ROOT / q1["primitive_channel"]["payload"]}
    for stage in reports[6:]:
        for entry in stage["entries"]:
            key = entry["theta"], entry["irrep"], entry["copy"]
            assert key not in primitive
            primitive[key] = ROOT / entry["payload"]
    assert len(primitive) == 18
    bindings = {str(path.relative_to(ROOT)): sha(path) for path in required}
    entries = []
    per_q = defaultdict(lambda: {"channels": 0, "terms": 0, "bytes": 0})
    for row in inventory["complete_irrep_rows"]:
        theta, label, q, power = (row[k] for k in ("theta", "irrep", "momentum_degree", "s_power"))
        for copy in range(1, row["hom_multiplicity"]+1):
            key = theta, label, copy
            path = (dressed if power else primitive)[key]
            terms, absolute_sum, maximum, size, digest = inspect(path, 32-theta)
            bound = absolute_sum * 14_400
            assert bound < 2**63 and terms <= 2_000_000
            entry = {"theta": theta, "formal_degree": 32-theta,
                     "q": q, "primitive_q": row["primitive_momentum_degree"],
                     "s_power": power, "irrep": label, "copy": copy,
                     "source_class": "dressed_reuse" if power else "new_primitive",
                     "payload": str(path.relative_to(ROOT)), "payload_sha256": digest,
                     "terms": terms, "bytes": size, "max_abs": maximum,
                     "absolute_sum": absolute_sum,
                     "conditional_membership_i64_bound_14400": bound}
            entries.append(entry)
            bindings[str(path.relative_to(ROOT))] = digest
            per_q[str(q)]["channels"] += 1
            per_q[str(q)]["terms"] += terms
            per_q[str(q)]["bytes"] += size
    assert len(entries) == 47
    assert sum(e["source_class"] == "new_primitive" for e in entries) == 18
    assert sum(e["source_class"] == "dressed_reuse" for e in entries) == 29
    report = {"schema": "p06-grade8-full47-source-manifest-v1", "passed": True,
              "complete_source_channels": 47,
              "new_primitive": 18, "dressed_reuse": 29,
              "entries": entries, "per_q": dict(per_q),
              "total_source_bytes": sum(e["bytes"] for e in entries),
              "max_source_terms": max(e["terms"] for e in entries),
              "max_conditional_membership_i64_bound_14400": max(e["conditional_membership_i64_bound_14400"] for e in entries),
              "input_sha256": bindings,
              "scope": "Complete producer-side 47-channel cyclic source payload census with dressed ABI/field lineage bindings and conditional absolute-sum i64 bounds. Per-q independent D5/cyclic audit coverage beyond q1/q2/q3 may still be pending. Exact GPU max mapped terms, VRAM, four-mode output, C/Fhat rank and selector are not certified."}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+"\n")
    print(sha(OUT), report["total_source_bytes"])


if __name__ == "__main__":
    main()
