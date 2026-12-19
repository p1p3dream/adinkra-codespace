#!/usr/bin/env python3
"""Exact q5 theta22 40100 E3 longitudinal target and cyclic GPU payload."""
from __future__ import annotations
import hashlib
import json
import math
import struct
import sys
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts/offshell11"))
from p06_grade16_q3_theta22_20100_cyclic import to_cuda
from p06_grade18_q4_20010_longitudinal_export import fifth
from p06_psi_gamma_traceless_highest import source_step

BASE = ROOT / "docs/11d-offshell-work/P06"
FIELD = BASE / "actual-image-curvature-fourform-grade12-q5-theta22-40100-aux-field-seed.json"
HIGHEST = BASE / "actual-image-curvature-fourform-grade12-q5-theta22-40100-aux-highest.bin"
PAYLOAD = BASE / "actual-image-curvature-fourform-grade12-q5-theta22-40100-aux-longitudinal.bin"
OUT = BASE / "actual-image-curvature-fourform-grade12-q5-theta22-40100-aux-longitudinal.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    field = json.loads(FIELD.read_text())
    assert field["passed"] and field["opposite_invariant_pairing"] == "1008"
    data = HIGHEST.read_bytes()
    assert data[:8] == b"P06G12H1"
    n = struct.unpack_from("<I", data, 8)[0]
    assert len(data) == 12 + 12*n
    seed = dict(struct.unpack_from("<Iq", data, 12 + 12*i) for i in range(n))
    assert n == field["theta22_highest_support"] == 62
    assert all(not source_step(seed, root, True) for root in range(5))
    paths = [tuple(x) for x in field["field_D5_paths"]]
    coeffs = field["field_D5_path_coefficients"]
    assert len(paths) == len(coeffs) == 114
    remaining = Counter(path[:depth] for path in paths
                        for depth in range(1, len(path)+1))
    cache = {(): seed}
    result = defaultdict(int)
    lengths = []
    for index, (path, scale) in enumerate(zip(paths, coeffs)):
        for depth in range(1, len(path)+1):
            prefix = path[:depth]
            if prefix not in cache:
                cache[prefix] = source_step(cache[prefix[:-1]], prefix[-1], False)
        state = cache[path]
        lengths.append(len(state))
        if scale:
            for mask, value in state.items():
                result[mask] += scale*value
        for depth in range(len(path), 0, -1):
            prefix = path[:depth]
            remaining[prefix] -= 1
            if not remaining[prefix]:
                del cache[prefix]
        if index % 10 == 0:
            print(index, len(state), len(result), len(cache), flush=True)
    state = {mask: value for mask, value in result.items() if value}
    assert state and all(mask.bit_count() == 22 for mask in state)
    assert all(not source_step(state, root, True) for root in range(4))
    assert not fifth(state, source_step)
    divisor = math.gcd(*state.values())
    state = {mask: value//divisor for mask, value in state.items()}
    payload, phases = to_cuda(state)
    assert phases == [-1] and all(mask.bit_count() == 10 for mask in payload)
    PAYLOAD.write_bytes(b"P06PSGH1" + struct.pack("<I", len(payload)) +
                        b"".join(struct.pack("<Iq", mask, value)
                                 for mask, value in sorted(payload.items())))
    # One PBW path coefficient perturbation changes the actual D5 target.
    first = next(i for i, c in enumerate(coeffs) if c)
    mutation = seed
    for root in paths[first]:
        mutation = source_step(mutation, root, False)
    assert mutation
    report = {"schema": "p06-grade12-q5-theta22-40100-aux-longitudinal-v1",
              "passed": True, "source_domain": field["source_domain"],
              "field_pairing": field["opposite_invariant_pairing"],
              "field_seed_sha256": sha(FIELD), "highest_payload_sha256": sha(HIGHEST),
              "D5_paths": len(paths), "path_support_max": max(lengths),
              "D5_source_support": len(state), "D5_source_divisor": divisor,
              "formal_degree": 10, "cyclic_phase": phases,
              "payload": str(PAYLOAD.relative_to(ROOT)),
              "payload_sha256": sha(PAYLOAD),
              "one_path_coefficient_mutation_changed_cells": len(mutation),
              "scope": "One correctly typed strict regular E3 q5 40100 longitudinal source, unique D5 120 line and cyclic target. C_sigma, Fhat, null selector and remaining grade12 hooks remain open."}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), len(state), divisor, phases)


if __name__ == "__main__":
    main()
