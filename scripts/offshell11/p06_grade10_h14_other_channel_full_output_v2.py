#!/usr/bin/env python3
"""Bounded all-charge h14 stream for source-guided non-q3 channels."""

import hashlib
import json
import struct
import sys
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
JET = BASE / "actual-image-curvature-fourform-grade10-h14-actual-source-jets-on-h12-kernel-v1.json"
GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
INDEX = int(sys.argv[1])
assert INDEX in (31, 32)
OUT = BASE / f"actual-image-curvature-fourform-grade10-h14-idx{INDEX}-full-output-stream-v2.json"
UNIT = BASE / f"actual-image-curvature-fourform-grade10-h14-idx{INDEX}-unit-v2.bin"
INPUTS = (0, 1, 2452, 27031, 54817)
ROW_CANARY = BASE / "actual-image-curvature-fourform-grade10-h14-full17-row0-296-dual-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def split_hash(records):
    digest = hashlib.sha256()
    for mask, value in sorted(records.items()):
        digest.update(struct.pack("<Iq", mask, value))
    return digest.hexdigest()


def main():
    assert not OUT.exists() and not UNIT.exists()
    manifest, jets, canary = [json.loads(path.read_text()) for path in (MANIFEST, JET, ROW_CANARY)]
    assert manifest["passed"] and jets["passed"] and canary["passed"]
    item = manifest["ordered_columns"][INDEX]
    entry = next(x for x in jets["active_h14_sources"] if x["source_index"] == INDEX)
    n, degree = entry["radical_degree"], item["formal_degree"]
    gb = GAMMA.read_bytes()
    gamma = np.frombuffer(gb, dtype="<i2", count=11 * 32 * 32, offset=72).astype(np.int64).reshape(11, 32, 32)
    h = np.eye(32, dtype=np.int64) + gamma[0] @ (gamma[1] + gamma[6])
    local = [(int(h[i, i]), int(h[i, 16 + i]), int(h[16 + i, i]), int(h[16 + i, 16 + i]))
             for i in range(16)]
    assert all(a * d - b * c == 2 for a, b, c, d in local)
    formal = formal_source(item)
    split = transform(formal, [(a, c, b, d) for a, b, c, d in local], n)
    assert all(value % 2 == 0 for value in split.values())
    split = {mask: value // 2 for mask, value in split.items() if value}
    assert len(split) == entry["filtered_split_support"]
    assert split_hash(split) == entry["split_sha256"]
    expanded = transform(split, local)
    divisor = 1 << (degree // 2)
    from math import gcd
    coefficient_gcd = 0
    for value in expanded.values():
        coefficient_gcd = gcd(coefficient_gcd, value)
    integer_scale = divisor // gcd(divisor, coefficient_gcd)
    exact_divisor = divisor // integer_scale
    assert all(value % exact_divisor == 0 for value in expanded.values())
    unit = {mask: value // exact_divisor for mask, value in expanded.items() if value}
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
            assert full.get(296, 0) == integer_scale * canary["full38_raw_target_row"][INDEX]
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
        print(INDEX, input_state, len(after), len(full), entries[-1]["absolute_charge_histogram"], flush=True)
    mutation = None
    for input_state in INPUTS:
        right = right_q.right_charge_input(input_state)
        for mask, value in sorted(unit.items()):
            delta_after = defaultdict(int)
            for state, factor in right.items():
                step, target = fock.direct_term_action(mask, state)
                if step:
                    delta_after[target] += factor * step * value
            delta = full_pbw({k: v for k, v in delta_after.items() if v}, pbw, inverse)
            if delta:
                mutation = {"input": input_state, "mask": mask, "original_coefficient": value,
                            "doubling_delta_nonzero": len(delta),
                            "doubling_delta_sha256": output_hash(delta),
                            "first_delta_cell": list(min(delta.items()))}
                break
        if mutation:
            break
    assert mutation is not None
    report = {
        "schema": "p06-grade10-h14-other-channel-full-output-v2",
        "passed": True,
        "source_index": INDEX,
        "radical_degree": n,
        "split_support": len(split),
        "unit_support": len(unit),
        "integer_scale_relative_to_normalized_source": integer_scale,
        "unit_payload": str(UNIT.relative_to(ROOT)),
        "unit_payload_sha256": sha(UNIT),
        "max_unit_absolute_coefficient": max(map(abs, unit.values())),
        "entries": entries,
        "one_record_doubling_mutation": mutation,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (MANIFEST, JET, GAMMA, fock.PBW, ROW_CANARY)},
        "scope": "Exact pair-factorized source-to-unit rotor and unfiltered full-PBW Fhat*T*right-Q output stream on five literal inputs for one h14 source channel with exact integer scale. Every Fock output charge is included. An independent full17 selected row is a positive canary and a one-record doubling mutation changes the full output. No selected11 target rank or ambient correction claim.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
