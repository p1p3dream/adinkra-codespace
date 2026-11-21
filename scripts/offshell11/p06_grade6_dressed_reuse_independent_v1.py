#!/usr/bin/env python3
"""Independent 38-channel grade-six s-dressed cyclic payload audit."""

import hashlib
import json
import struct
from collections import defaultdict
from pathlib import Path

from p06_grade6_contracted_highest_export_v1 import rank_mod

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
INVENTORY = P06 / "actual-image-curvature-fourform-grade6-regular-hom-inventory-v1.json"
AVAILABILITY = P06 / "actual-image-curvature-fourform-grade6-payload-availability-v1.json"
OLD = P06 / "actual-image-curvature-fourform-grade10-full38-source-manifest.json"
OUT = P06 / "actual-image-curvature-fourform-grade6-dressed-reuse-independent-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sparse(path, degree):
    blob = path.read_bytes()
    assert blob[:8] == b"P06PSGH1"
    n = struct.unpack_from("<I", blob, 8)[0]
    assert len(blob) == 12 + 12*n
    rows = [struct.unpack_from("<Iq", blob, 12 + 12*i) for i in range(n)]
    assert rows == sorted(rows) and len(dict(rows)) == n
    assert all(mask.bit_count() == degree and value for mask, value in rows)
    return dict(rows), hashlib.sha256(blob).hexdigest()


def main():
    assert not OUT.exists()
    inventory, available, old = [json.loads(path.read_text())
                                 for path in (INVENTORY, AVAILABILITY, OLD)]
    assert all(item["passed"] for item in (inventory, available, old))
    assert inventory["complete_strict_regular_source_dimension"] == 56
    expected = {}
    for row in inventory["complete_irrep_rows"]:
        if row["s_power"]:
            for copy in range(1, row["hom_multiplicity"] + 1):
                expected[row["theta"], row["irrep"], copy] = row
    assert len(expected) == 38
    old_payloads = {item["payload"]: item for item in old["ordered_columns"]}
    groups = defaultdict(list)
    bindings = {str(path.relative_to(ROOT)): sha(path)
                for path in (INVENTORY, AVAILABILITY, OLD)}
    records = []
    for candidate in available["channels"]:
        if not candidate["s_power"]:
            continue
        key = candidate["theta"], candidate["irrep"], candidate["copy"]
        assert key in expected
        row = expected.pop(key)
        reuse = candidate["candidate_reuse"]
        assert candidate["candidate_count"] == 1 and reuse
        assert candidate["q"] == row["momentum_degree"]
        assert candidate["primitive_q"] == row["primitive_momentum_degree"]
        assert candidate["s_power"] == row["s_power"]
        assert reuse["manifest_s_power"] + 1 == candidate["s_power"]
        assert reuse["primitive_q"] == candidate["primitive_q"]
        assert reuse["theta"] == candidate["theta"]
        path = ROOT / reuse["payload"]
        assert reuse["payload"] in old_payloads
        old_item = old_payloads[reuse["payload"]]
        assert old_item["s_power"] == candidate["s_power"] - 1
        assert old_item["q"] == candidate["q"] - 2
        assert old_item["payload_sha256"] == reuse["payload_sha256"]
        state, digest = sparse(path, 32 - candidate["theta"])
        assert digest == reuse["payload_sha256"]
        groups[candidate["theta"], candidate["irrep"]].append(state)
        bindings[str(path.relative_to(ROOT))] = digest
        records.append({"theta": candidate["theta"], "irrep": candidate["irrep"],
                        "copy": candidate["copy"], "q": candidate["q"],
                        "s_power": candidate["s_power"],
                        "old_q": old_item["q"], "old_s_power": old_item["s_power"],
                        "terms": len(state), "payload": reuse["payload"],
                        "payload_sha256": digest})
    assert not expected and len(records) == 38
    ranks = []
    for (theta, label), states in sorted(groups.items()):
        row = {"theta": theta, "irrep": label, "copies": len(states),
               "two_prime_ranks": {str(prime): rank_mod(states, prime)
                                   for prime in (1000000007, 2147483647)}}
        assert all(value == len(states) for value in row["two_prime_ranks"].values())
        ranks.append(row)
    report = {"schema": "p06-grade6-dressed-reuse-independent-v1", "passed": True,
              "dressed_channels": 38, "group_ranks": ranks, "records": records,
              "s_multiplication_exact_at_s1": True,
              "input_sha256": bindings,
              "scope": "All 38 grade-six s-dressed channels have exact old-grade-ten polynomial lineage, hash-verified cyclic payloads and two-prime same-irrep copy rank. This certifies source payload reuse at normalized nonnull s=1, not the complete 56-channel GPU bound, C/Fhat rank, selector or universal parent theorem."}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), len(records), len(ranks))


if __name__ == "__main__":
    main()
