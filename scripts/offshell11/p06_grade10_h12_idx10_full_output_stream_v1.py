#!/usr/bin/env python3
"""Bounded all-output-charge h12 stream from source index10."""

import hashlib
import json
import struct
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q
from p06_grade10_h12_full21_row0_2_dual_independent_v1 import formal_source, transform
from p06_grade10_h14_idx4_full_output_stream_v1 import full_pbw, output_hash


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
MANIFEST = BASE / "actual-image-curvature-fourform-grade10-full38-source-manifest.json"
FORMAL = BASE / "actual-image-curvature-fourform-grade10-h12-formal-source-cache-v1.json"
GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
OUT = BASE / "actual-image-curvature-fourform-grade10-h12-idx10-full-output-stream-v1.json"
UNIT = BASE / "actual-image-curvature-fourform-grade10-h12-idx10-unit-v1.bin"
INPUTS = (0, 1, 2452, 27031)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists() and not UNIT.exists()
    manifest, cache = [json.loads(path.read_text()) for path in (MANIFEST, FORMAL)]
    assert manifest["passed"] and cache["passed"]
    item = manifest["ordered_columns"][10]
    cache_entry = next(entry for entry in cache["entries"] if entry["index"] == 10)
    assert cache_entry["radical_degree"] == 8
    degree = item["formal_degree"]
    assert degree == cache_entry["formal_degree"]
    gb = GAMMA.read_bytes()
    gamma = np.frombuffer(gb, dtype="<i2", count=11 * 32 * 32, offset=72).astype(np.int64).reshape(11, 32, 32)
    h = np.eye(32, dtype=np.int64) + gamma[0] @ (gamma[1] + gamma[6])
    local_forward = [(int(h[i, i]), int(h[i, 16 + i]), int(h[16 + i, i]), int(h[16 + i, 16 + i]))
                     for i in range(16)]
    assert all(a * d - b * c == 2 for a, b, c, d in local_forward)
    formal = formal_source(item)
    assert len(formal) == cache_entry["formal_support"]
    split = transform(formal, [(a, c, b, d) for a, b, c, d in local_forward], 8)
    assert all(value % 2 == 0 for value in split.values())
    split = {mask: value // 2 for mask, value in split.items() if value}
    expanded = transform(split, local_forward)
    divisor = 1 << (degree // 2)
    assert all(value % divisor == 0 for value in expanded.values())
    unit = {mask: value // divisor for mask, value in expanded.items() if value}
    assert all(-(1 << 63) <= value < (1 << 63) for value in unit.values())
    UNIT.write_bytes(b"P06F14O1" + struct.pack("<I", len(unit)) + b"".join(
        struct.pack("<Iq", mask, value) for mask, value in sorted(unit.items())))
    prepared = fock.terms(sorted(unit.items()))
    pbw = fock.load_pbw()
    inverse = {state: index for index, state in enumerate(pbw[0])}
    assert len(inverse) == 65536
    entries = []
    for input_state in INPUTS:
        right = right_q.right_charge_input(input_state)
        after = defaultdict(int)
        for state, factor in right.items():
            for output_state, value in fock.source_action(state, prepared).items():
                after[output_state] += factor * value
        after = {state: value for state, value in after.items() if value}
        full = full_pbw(after, pbw, inverse)
        if input_state == 0:
            assert full.get(2, 0) == -430848000
            assert full.get(32771, 0) == 35481600
        charges = Counter(abs(fock.charge(state)) for state in full)
        entries.append({
            "input": input_state,
            "right_q": sorted(right.items()),
            "after_t_nonzero": len(after),
            "all_output_nonzero": len(full),
            "all_output_sha256": output_hash(full),
            "absolute_charge_histogram": {str(key): value for key, value in sorted(charges.items())},
            "largest_output_cells": [[state, value] for state, value in sorted(full.items(),
                                                                                key=lambda kv: (-abs(kv[1]), kv[0]))[:24]],
        })
        print(input_state, len(after), len(full), entries[-1]["absolute_charge_histogram"], flush=True)
    report = {
        "schema": "p06-grade10-h12-idx10-full-output-stream-v1",
        "passed": True,
        "source_index": 10,
        "split_support": len(split),
        "unit_support": len(unit),
        "unit_payload": str(UNIT.relative_to(ROOT)),
        "unit_payload_sha256": sha(UNIT),
        "max_unit_absolute_coefficient": max(map(abs, unit.values())),
        "entries": entries,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (MANIFEST, FORMAL, GAMMA, fock.PBW)},
        "scope": "Exact pair-factorized source-to-unit rotor and unfiltered full-PBW Fhat*T*right-Q output stream on four literal inputs for one h12 source index10. All output Fock charges are included. Known literal row0→2/32771 duals are positive canaries. No selected11 target map, ambient correction, or selector inference.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
