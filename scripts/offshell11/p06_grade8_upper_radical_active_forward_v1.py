#!/usr/bin/env python3
"""Exact upper-radical forward image of every active grade-eight source."""

import argparse
import hashlib
import json
import struct
from collections import defaultdict
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q
from p06_grade10_h12_full21_row0_2_dual_independent_v1 import formal_source, transform
from p06_grade10_h14_idx4_full_output_stream_v1 import full_pbw, output_hash


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
MANIFEST = BASE / "actual-image-curvature-fourform-grade8-full47-source-manifest-v1.json"
GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--height", type=int, choices=(13, 15), required=True)
    parser.add_argument("--input-state", type=int, required=True)
    args = parser.parse_args()
    height = args.height
    state = args.input_state
    assert 0 <= state < 65536
    CENSUS = BASE / f"actual-image-curvature-fourform-grade8-full47-h{height}-radical-support-v1.json"
    out = BASE / f"actual-image-curvature-fourform-grade8-h{height}-active-input{state}-forward-v1.json"
    assert not out.exists()
    manifest, census = [json.loads(path.read_text()) for path in (MANIFEST, CENSUS)]
    assert manifest["passed"] and census["passed"]
    assert len(manifest["entries"]) == len(census["rows"]) == 47
    active = census["active_source_indices"]
    assert census["radical_height"] == height
    assert active == [row["source_index"] for row in census["rows"] if row["radical_nonzero_support"] > 0]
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
    right = right_q.right_charge_input(state)
    assert right
    pbw = fock.load_pbw()
    inverse_pbw = {value: i for i, value in enumerate(pbw[0])}
    rows = []
    for index in active:
        source = manifest["entries"][index]
        actual = census["rows"][index]
        assert sha(ROOT / source["payload"]) == source["payload_sha256"]
        formal = formal_source(dict(source, theta_degree=source["theta"]))
        assert formal and len(formal) == actual["formal_support"]
        split_numerator = transform(formal, inverse_local, height)
        assert all(value % 2 == 0 for value in split_numerator.values())
        split = {mask: value // 2 for mask, value in split_numerator.items() if value}
        assert len(split) == actual["radical_nonzero_support"]
        unit = transform(split, forward_local)
        assert unit and all(mask.bit_count() == source["formal_degree"] for mask in unit)
        assert all(-(1 << 63) <= value < 1 << 63 for value in unit.values())
        prepared = fock.terms(sorted(unit.items()))
        after = defaultdict(int)
        for intermediate, factor in right.items():
            for output, value in fock.source_action(intermediate, prepared).items():
                after[output] += factor * value
        after = {key: value for key, value in after.items() if value}
        full = full_pbw(after, pbw, inverse_pbw)
        rows.append({
            "source_index": index,
            "denominator": 1 << (source["formal_degree"] // 2),
            "formal_support": len(formal),
            "split_support": len(split),
            "unit_support": len(unit),
            "after_t_support": len(after),
            "full_output_support": len(full),
            "full_output_numerator_sha256": output_hash(full),
            "full_output_numerator": [[output, value] for output, value in sorted(full.items())],
        })
        print(index, len(unit), len(full), flush=True)
    result = {
        "schema": "p06-grade8-upper-radical-active-source-forward-v1",
        "passed": True,
        "radical_height": height,
        "literal_input": state,
        "right_q": [[key, value] for key, value in sorted(right.items())],
        "actual_active_source_indices": active,
        "rows": rows,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (MANIFEST, CENSUS, GAMMA, fock.PBW, Path(__file__))},
        "scope": "Source-side forward upper-radical target image at one specified Fock input for every actually active source channel. Other inputs, ambient corrections, selector rank and irreducibility are separate.",
    }
    out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(out), state, len(rows), flush=True)


if __name__ == "__main__":
    main()
