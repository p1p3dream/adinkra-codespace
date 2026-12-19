#!/usr/bin/env python3
"""Complete the two missing grade-six primitive highest lines exactly."""

import hashlib
import json
import struct
from pathlib import Path

from p06_grade6_contracted_highest_export_v1 import rank_mod, read_sparse as read_grade8
from p06_grade8_fresh_highest_kernel_v1 import rows_for
from p06_psi_gamma_traceless_highest import source_step

import sys
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
from generate_level18_direct_kernels import PRIME, primitive_integer_nullspace, sparse_echelon

P06 = ROOT / "docs/11d-offshell-work/P06"
CONTRACTED = P06 / "actual-image-curvature-fourform-grade6-contracted-highest-export-v1.json"
OUT = P06 / "actual-image-curvature-fourform-grade6-complete18-highest-manifest-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_grade6(path):
    blob = path.read_bytes()
    assert blob[:8] == b"P06G06H1"
    n = struct.unpack_from("<I", blob, 8)[0]
    assert len(blob) == 12 + 12 * n
    rows = [struct.unpack_from("<Iq", blob, 12 + 12 * i) for i in range(n)]
    assert rows == sorted(rows) and len(dict(rows)) == n
    return dict(rows)


def main():
    assert not OUT.exists()
    contracted = json.loads(CONTRACTED.read_text())
    assert contracted["passed"] and len(contracted["records"]) == 16
    records = []
    bindings = {str(CONTRACTED.relative_to(ROOT)): sha(CONTRACTED)}
    states = {}
    for item in contracted["records"]:
        path = ROOT / item["payload"]
        assert sha(path) == item["payload_sha256"]
        state = read_grade6(path)
        assert len(state) == item["highest_terms"]
        assert all(not source_step(state, root, True) for root in range(5))
        states.setdefault((item["theta"], item["irrep"]), []).append(state)
        records.append(item)
        bindings[str(path.relative_to(ROOT))] = sha(path)
    direct = []
    for label, expected_nullity in (("40010", 2), ("50100", 1)):
        source, rows = rows_for(18, label)
        pivots, width = sparse_echelon(rows, len(source), PRIME)
        assert len(source) - len(pivots) == expected_nullity
        free, vectors = primitive_integer_nullspace(rows, len(source), pivots, PRIME)
        assert len(vectors) == expected_nullity
        candidates = [{mask: value for mask, value in zip(source, vector) if value}
                      for vector in vectors]
        assert all(state and all(not source_step(state, root, True)
                                 for root in range(5)) for state in candidates)
        existing = states.get((18, label), [])
        selected = next((candidate for candidate in candidates
                         if rank_mod(existing + [candidate], 1000000007) == len(existing) + 1), None)
        assert selected is not None
        assert rank_mod(existing + [selected], 2147483647) == expected_nullity
        copy = len(existing) + 1
        path = P06 / (f"actual-image-curvature-fourform-grade6-theta18-"
                      f"{label}-copy{copy}-highest-direct-v1.bin")
        assert not path.exists()
        path.write_bytes(b"P06G06H1" + struct.pack("<I", len(selected)) +
                         b"".join(struct.pack("<Iq", mask, value)
                                  for mask, value in sorted(selected.items())))
        item = {"theta": 18, "irrep": label, "copy": copy,
                "highest_terms": len(selected), "max_abs": max(map(abs, selected.values())),
                "payload": str(path.relative_to(ROOT)), "payload_sha256": sha(path),
                "payload_bytes": path.stat().st_size, "construction": "direct_exact_kernel"}
        records.append(item)
        bindings[str(path.relative_to(ROOT))] = sha(path)
        states.setdefault((18, label), []).append(selected)
        direct.append({"irrep": label, "source_columns": len(source),
                       "raising_rows": len(rows), "raising_entries": sum(map(len, rows)),
                       "modular_prime": PRIME, "modular_rank": len(pivots),
                       "exact_nullity": expected_nullity, "free_columns": free,
                       "maximum_pivot_width": width, "selected_copy": copy,
                       "selected_support": len(selected),
                       "combined_rank_two_primes": {
                           str(prime): rank_mod(existing + [selected], prime)
                           for prime in (1000000007, 2147483647)}})
    assert len(records) == 18
    expected = {(8, "00100"): 1, (10, "00010"): 1, (12, "20100"): 2,
                (14, "20010"): 4, (14, "30100"): 2, (16, "30010"): 3,
                (16, "40100"): 2, (18, "40010"): 2, (18, "50100"): 1}
    assert {key: len(value) for key, value in states.items()} == expected
    ranks = []
    for key, group in sorted(states.items()):
        row = {"theta": key[0], "irrep": key[1], "copies": len(group),
               "two_prime_ranks": {str(prime): rank_mod(group, prime)
                                   for prime in (1000000007, 2147483647)}}
        assert all(value == len(group) for value in row["two_prime_ranks"].values())
        ranks.append(row)
    report = {"schema": "p06-grade6-complete18-highest-manifest-v1", "passed": True,
              "complete_primitive_highest_count": 18, "entries": records,
              "group_ranks": ranks, "direct_kernel_audits": direct,
              "total_highest_payload_bytes": sum(item["payload_bytes"] for item in records),
              "input_sha256": bindings,
              "scope": "All eighteen grade-six primitive highest lines are materialized with exact all-five raising checks, two-prime group ranks and direct rank-nullity certificates for the last two lines. D5 descendant routes, cyclic source payloads, dressed normalization, generic-nonnull C/Fhat and selector remain open."}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), len(records), report["total_highest_payload_bytes"])


if __name__ == "__main__":
    main()
