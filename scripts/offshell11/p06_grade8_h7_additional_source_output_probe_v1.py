#!/usr/bin/env python3
"""Exact h7 input-zero forward outputs for one omitted active source channel."""

import argparse
import hashlib
import json
import math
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
MANIFEST = BASE / "actual-image-curvature-fourform-grade8-full47-source-manifest-v1.json"
AUDIT = BASE / "actual-image-curvature-fourform-grade8-full47-source-manifest-independent-v1.json"
CENSUS = BASE / "actual-image-curvature-fourform-grade8-full47-actual-radical-census-v1.json"
GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--source-index", type=int, required=True)
    args = parser.parse_args()
    index = args.source_index
    out = BASE / f"actual-image-curvature-fourform-grade8-h7-source{index}-input0-output-probe-v1.json"
    assert not out.exists()
    manifest, audit, census = [json.loads(path.read_text())
                               for path in (MANIFEST, AUDIT, CENSUS)]
    assert manifest["passed"] and audit["passed"] and census["passed"]
    assert len(manifest["entries"]) == len(census["rows"]) == 47
    assert 0 <= index < 47
    source = manifest["entries"][index]
    actual = census["rows"][index]
    assert actual["source_index"] == index and actual["radical_support_counts"]["7"] > 0
    assert sha(ROOT / source["payload"]) == source["payload_sha256"]
    blob = GAMMA.read_bytes()
    assert blob[:8] == b"SQPGATE1"
    gamma = np.frombuffer(blob, dtype="<i2", count=11 * 32 * 32,
                          offset=72).astype(np.int64).reshape(11, 32, 32)
    h = np.eye(32, dtype=np.int64) + gamma[0] @ (gamma[1] + gamma[6])
    inverse = np.eye(32, dtype=np.int64) - gamma[0] @ (gamma[1] + gamma[6])
    assert np.array_equal(h @ inverse, 2 * np.eye(32, dtype=np.int64))
    inverse_local = [(int(inverse[i, i]), int(inverse[i, 16 + i]),
                      int(inverse[16 + i, i]), int(inverse[16 + i, 16 + i]))
                     for i in range(16)]
    forward_local = [(int(h[i, i]), int(h[i, 16 + i]),
                      int(h[16 + i, i]), int(h[16 + i, 16 + i]))
                     for i in range(16)]
    formal = formal_source(dict(source, theta_degree=source["theta"]))
    assert formal and len(formal) == actual["formal_support"]
    assert all(mask.bit_count() == source["formal_degree"] for mask in formal)
    rotated = transform(formal, inverse_local, 7)
    assert rotated and all((mask & 65535).bit_count() == 7 for mask in rotated)
    assert all(value % 2 == 0 for value in rotated.values())
    split = {mask: value // 2 for mask, value in rotated.items() if value}
    assert len(split) == actual["radical_support_counts"]["7"]
    unit = transform(split, forward_local)
    assert unit and all(mask.bit_count() == source["formal_degree"] for mask in unit)
    assert all(-(1 << 63) <= value < 1 << 63 for value in unit.values())
    prepared = fock.terms(sorted(unit.items()))
    right = right_q.right_charge_input(0)
    assert right == {32768: -1}
    after = defaultdict(int)
    for state, factor in right.items():
        for output, value in fock.source_action(state, prepared).items():
            after[output] += factor * value
    after = {state: value for state, value in after.items() if value}
    pbw = fock.load_pbw()
    full = full_pbw(after, pbw, {state: i for i, state in enumerate(pbw[0])})
    denominator = 1 << (source["formal_degree"] // 2)
    result = {
        "schema": "p06-grade8-h7-additional-source-output-probe-v1",
        "passed": True,
        "source_index": index,
        "literal_input": 0,
        "formal_degree": source["formal_degree"],
        "formal_support": len(formal),
        "split_support": len(split),
        "unit_support": len(unit),
        "after_t_support": len(after),
        "full_output_support": len(full),
        "full_output_numerator_sha256": output_hash(full),
        "full_output_numerator_gcd": math.gcd(*full.values()) if full else 0,
        "denominator": denominator,
        "absolute_charge_histogram": {str(k): v for k, v in sorted(
            Counter(abs(fock.charge(state)) for state in full).items())},
        "full_output_numerator": [[state, value] for state, value in sorted(full.items())],
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (MANIFEST, AUDIT, CENSUS, GAMMA, fock.PBW, Path(__file__))},
        "scope": "One actual h7-active source forward output at input zero. Source-only; no ambient correction or full selector conclusion.",
    }
    out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(out), index, len(split), len(full), flush=True)


if __name__ == "__main__":
    main()
