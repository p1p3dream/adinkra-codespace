#!/usr/bin/env python3
"""Assemble the complete strict regular-G4 grade-six cyclic source census."""

import hashlib
import json
from collections import defaultdict
from pathlib import Path

from p06_grade8_full47_source_manifest_v1 import inspect

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
OUT = P06 / "actual-image-curvature-fourform-grade6-full56-source-manifest-v1.json"
INVENTORY = P06 / "actual-image-curvature-fourform-grade6-regular-hom-inventory-v1.json"
AVAILABILITY = P06 / "actual-image-curvature-fourform-grade6-payload-availability-v1.json"
DRESSED = P06 / "actual-image-curvature-fourform-grade6-dressed-reuse-independent-v1.json"
HIGHEST = P06 / "actual-image-curvature-fourform-grade6-complete18-highest-manifest-v1.json"
Q1 = P06 / "actual-image-curvature-fourform-grade6-q1-theta8-00100-cyclic-canary-v1.json"
Q6_50100 = P06 / "actual-image-curvature-fourform-grade6-q6-50100-longitudinal-v1.json"
STAGES = [P06 / f"actual-image-curvature-fourform-grade6-q{q}-primitive-longitudinal-stage-v1.json"
          for q in range(2, 7)]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    required = [INVENTORY, AVAILABILITY, DRESSED, HIGHEST, Q1, Q6_50100, *STAGES]
    reports = [json.loads(path.read_text()) for path in required]
    assert all(report["passed"] for report in reports)
    inventory, availability, dressed, highest, q1, q6_50100 = reports[:6]
    assert inventory["complete_strict_regular_source_dimension"] == 56
    assert availability["source_channels"] == 56
    assert dressed["dressed_channels"] == 38
    assert highest["complete_primitive_highest_count"] == 18
    dressed_paths = {(item["theta"], item["irrep"], item["copy"]): ROOT / item["payload"]
                     for item in dressed["records"]}
    primitive_paths = {(8, "00100", 1): ROOT / q1["payload"],
                       (18, "50100", 1): ROOT / q6_50100["payload"]}
    for stage in reports[6:]:
        for item in stage["entries"]:
            key = item["theta"], item["irrep"], item["copy"]
            assert key not in primitive_paths
            primitive_paths[key] = ROOT / item["payload"]
    assert len(primitive_paths) == 18 and len(dressed_paths) == 38
    bindings = {str(path.relative_to(ROOT)): sha(path) for path in required}
    entries = []
    per_q = defaultdict(lambda: {"channels": 0, "terms": 0, "bytes": 0})
    for row in inventory["complete_irrep_rows"]:
        theta, label, q, power = (row[key] for key in
                                  ("theta", "irrep", "momentum_degree", "s_power"))
        assert theta == 6 + 2*q
        for copy in range(1, row["hom_multiplicity"] + 1):
            key = theta, label, copy
            path = (dressed_paths if power else primitive_paths)[key]
            terms, absolute_sum, maximum, size, digest = inspect(path, 32-theta)
            bound = 14400 * absolute_sum
            assert bound < 2**63 and terms <= 500000 and maximum <= 20000000
            entry = {"index": len(entries), "theta": theta,
                     "formal_degree": 32-theta, "q": q,
                     "primitive_q": row["primitive_momentum_degree"],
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
    assert len(entries) == 56
    assert sum(item["source_class"] == "new_primitive" for item in entries) == 18
    assert sum(item["source_class"] == "dressed_reuse" for item in entries) == 38
    report = {"schema": "p06-grade6-full56-source-manifest-v1", "passed": True,
              "complete_source_channels": 56,
              "new_primitive": 18, "dressed_reuse": 38,
              "entries": entries, "per_q": dict(per_q),
              "total_source_bytes": sum(item["bytes"] for item in entries),
              "max_source_terms": max(item["terms"] for item in entries),
              "max_source_abs": max(item["max_abs"] for item in entries),
              "max_conditional_membership_i64_bound_14400": max(
                  item["conditional_membership_i64_bound_14400"] for item in entries),
              "input_sha256": bindings,
              "scope": "Complete producer-side 56-channel grade-six cyclic source census, with exact primitive and s-dressed lineage, payload hashes, CUDA count/source-absolute caps and conditional absolute-sum signed-64-bit bounds. Independent descendant replay, GPU assembly capacity, all-charge C/Fhat and selector remain open."}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), report["total_source_bytes"], report["max_source_terms"])


if __name__ == "__main__":
    main()
