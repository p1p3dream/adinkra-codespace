#!/usr/bin/env python3
"""Export grade-six highest seeds by exact Lefschetz contraction of grade eight."""

import hashlib
import json
import math
import struct
from collections import defaultdict
from pathlib import Path

from p06_grade18_hook_highest_seeds import wedge_sign
from p06_psi_gamma_traceless_highest import source_step

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
MANIFEST = P06 / "actual-image-curvature-fourform-grade8-complete18-highest-manifest-v1.json"
INVENTORY = P06 / "actual-image-curvature-fourform-grade6-regular-hom-inventory-v1.json"
OUT = P06 / "actual-image-curvature-fourform-grade6-contracted-highest-export-v1.json"
PRIMES = (1000000007, 2147483647)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_sparse(path):
    blob = path.read_bytes()
    assert blob[:8] == b"P06G08H1"
    count = struct.unpack_from("<I", blob, 8)[0]
    assert len(blob) == 12 + 12 * count
    rows = [struct.unpack_from("<Iq", blob, 12 + 12 * i) for i in range(count)]
    assert rows == sorted(rows) and len(dict(rows)) == count
    return dict(rows)


def contract(state):
    output = defaultdict(int)
    for mask, coefficient in state.items():
        for i in range(16):
            pair = (1 << i) | (1 << (31 - i))
            if mask & pair != pair:
                continue
            target = mask ^ pair
            phase = -1 if (i & 21).bit_count() & 1 else 1
            output[target] += phase * wedge_sign(pair, target) * coefficient
    return {mask: value for mask, value in output.items() if value}


def rank_mod(states, prime):
    pivots = {}
    for mask in sorted(set().union(*(state.keys() for state in states))):
        row = [state.get(mask, 0) % prime for state in states]
        for pivot, old in sorted(pivots.items()):
            if row[pivot]:
                factor = row[pivot]
                row = [(a - factor * b) % prime for a, b in zip(row, old)]
        pivot = next((i for i, value in enumerate(row) if value), None)
        if pivot is not None:
            inverse = pow(row[pivot], -1, prime)
            pivots[pivot] = [value * inverse % prime for value in row]
            if len(pivots) == len(states):
                break
    return len(pivots)


def main():
    assert not OUT.exists()
    manifest = json.loads(MANIFEST.read_text())
    inventory = json.loads(INVENTORY.read_text())
    assert manifest["passed"] and inventory["passed"]
    assert len(manifest["entries"]) == 18
    expected = {(row["theta"], row["irrep"]): row["hom_multiplicity"]
                for row in inventory["complete_irrep_rows"] if row["s_power"] == 0}
    assert sum(expected.values()) == 18
    groups = defaultdict(list)
    bindings = {str(path.relative_to(ROOT)): sha(path) for path in (MANIFEST, INVENTORY)}
    for entry in manifest["entries"]:
        key = (entry["theta"] - 2, entry["irrep"])
        if key not in expected:
            continue
        path = ROOT / entry["highest_payload"]
        assert sha(path) == entry["highest_payload_sha256"]
        state = read_sparse(path)
        assert len(state) == entry["highest_support"]
        assert all(not source_step(state, root, True) for root in range(5))
        contracted = contract(state)
        assert all(mask.bit_count() == key[0] for mask in contracted)
        assert all(not source_step(contracted, root, True) for root in range(5))
        groups[key].append((entry["copy"], contracted, path))
        bindings[str(path.relative_to(ROOT))] = sha(path)
    records = []
    group_reports = []
    for key in sorted(expected):
        candidates = groups[key]
        selected = []
        ranks = []
        for copy, state, path in candidates:
            if not state:
                continue
            previous = [item[1] for item in selected]
            if rank_mod(previous + [state], PRIMES[0]) > len(previous):
                selected.append((copy, state, path))
        for prime in PRIMES:
            ranks.append(rank_mod([item[1] for item in selected], prime))
        assert ranks == [len(selected)] * len(PRIMES)
        assert len(selected) <= expected[key]
        for local_copy, (source_copy, state, path) in enumerate(selected, 1):
            divisor = math.gcd(*state.values())
            primitive = {mask: value // divisor for mask, value in state.items()}
            payload = P06 / (f"actual-image-curvature-fourform-grade6-theta{key[0]}-"
                             f"{key[1]}-copy{local_copy}-highest-contracted-v1.bin")
            assert not payload.exists()
            payload.write_bytes(b"P06G06H1" + struct.pack("<I", len(primitive)) +
                                b"".join(struct.pack("<Iq", mask, value)
                                         for mask, value in sorted(primitive.items())))
            records.append({"theta": key[0], "irrep": key[1], "copy": local_copy,
                            "grade8_source_copy": source_copy,
                            "source_terms": len(read_sparse(path)),
                            "highest_terms": len(primitive),
                            "gcd_divisor": divisor,
                            "max_abs": max(map(abs, primitive.values())),
                            "payload": str(payload.relative_to(ROOT)),
                            "payload_sha256": sha(payload),
                            "payload_bytes": payload.stat().st_size})
        group_reports.append({"theta": key[0], "irrep": key[1],
                              "expected_multiplicity": expected[key],
                              "grade8_candidates": len(candidates),
                              "selected_rank": len(selected),
                              "two_prime_ranks": dict(zip(map(str, PRIMES), ranks))})
    assert len(records) == 16
    assert sum(item["expected_multiplicity"] for item in group_reports) == 18
    missing = [{"theta": item["theta"], "irrep": item["irrep"],
                "copies": item["expected_multiplicity"] - item["selected_rank"]}
               for item in group_reports if item["expected_multiplicity"] > item["selected_rank"]]
    assert missing == [{"theta": 18, "irrep": "40010", "copies": 1},
                       {"theta": 18, "irrep": "50100", "copies": 1}]
    report = {"schema": "p06-grade6-contracted-highest-export-v1", "passed": True,
              "contracted_independent_highest_count": len(records),
              "unresolved_primitive_highest_count": 2,
              "missing": missing, "groups": group_reports, "records": records,
              "input_sha256": bindings,
              "scope": "Exact Lefschetz contraction of hash-pinned grade-eight highest seeds, complete raising checks and two-prime independent rank. Sixteen of eighteen grade-six primitive highest lines are materialized. The two missing theta18 lines, D5 descent, cyclic export, field factors, GPU capacity and selector remain open."}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), len(records), missing)


if __name__ == "__main__":
    main()
