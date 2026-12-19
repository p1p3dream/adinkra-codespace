#!/usr/bin/env python3
"""Independent full-47 dual for one lower-radical grade-eight row."""

import argparse
import hashlib
import json
import struct
from fractions import Fraction
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q
from p06_grade14_h8_q1_dual_target_probe import allowed_masks
from p06_grade10_h12_full21_row0_2_dual_independent_v1 import formal_source, transform


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
MANIFEST = BASE / "actual-image-curvature-fourform-grade8-full47-source-manifest-v1.json"
GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--height", type=int, choices=(1, 3, 5), required=True)
    parser.add_argument("--input-state", type=int, required=True)
    parser.add_argument("--output", type=int, required=True)
    args = parser.parse_args()
    out = BASE / f"actual-image-curvature-fourform-grade8-h{args.height}-row{args.input_state}-{args.output}-full47-dual-v1.json"
    assert not out.exists()
    manifest = json.loads(MANIFEST.read_text())
    assert manifest["passed"] and len(manifest["entries"]) == 47
    right = right_q.right_charge_input(args.input_state)
    assert len(right) == 1
    right_state, right_factor = next(iter(right.items()))
    states, starts, sizes, offsets, matrix = fock.load_pbw()
    inverse = {state: i for i, state in enumerate(states)}
    target = inverse[args.output]
    reverse = []
    for i, state in enumerate(states):
        j = target - starts[i]
        if not 0 <= j < sizes[i]:
            continue
        raw = matrix[offsets[i] + j]
        assert raw % 256 == 0
        factor = raw // 256 + (660 if i == target else 0)
        if factor:
            reverse.append((state, factor))
    assert reverse
    blob = GAMMA.read_bytes()
    assert blob[:8] == b"SQPGATE1"
    gamma = np.frombuffer(blob, dtype="<i2", count=11 * 32 * 32,
                          offset=72).astype(np.int64).reshape(11, 32, 32)
    c = gamma[0] @ (gamma[1] + gamma[6])
    local = []
    for matrix32 in (np.eye(32, dtype=np.int64) + c,
                     np.eye(32, dtype=np.int64) - c):
        local.append([(int(matrix32[i, i]), int(matrix32[16 + i, i]),
                       int(matrix32[i, 16 + i]), int(matrix32[16 + i, 16 + i]))
                      for i in range(16)])
    degrees = sorted({item["formal_degree"] for item in manifest["entries"]})
    duals = {}
    supports = {}
    for degree in degrees:
        unit = {}
        for projected_state, projector_factor in reverse:
            for mask in allowed_masks(right_state, projected_state, degree):
                factor, actual_output = fock.direct_term_action(mask, right_state)
                if factor:
                    assert actual_output == projected_state
                    unit[mask] = unit.get(mask, 0) + projector_factor * right_factor * factor
        unit = {mask: value for mask, value in unit.items() if value}
        if not unit:
            continue
        split = transform(unit, local[0], args.height)
        if not split:
            continue
        formal = transform(split, local[1])
        duals[degree] = formal
        supports[str(degree)] = {"unit": len(unit), "split": len(split),
                                 "formal": len(formal)}
        print("degree", degree, supports[str(degree)], flush=True)
    values = []
    for index, item in enumerate(manifest["entries"]):
        degree = item["formal_degree"]
        if degree not in duals:
            value = Fraction(0)
        else:
            source = formal_source(dict(item, theta_degree=item["theta"]))
            numerator = sum(coefficient * duals[degree].get(mask, 0)
                            for mask, coefficient in source.items())
            value = Fraction(numerator, 1 << (degree // 2 + 1))
        if value:
            values.append([index, str(value)])
        print("source", index, str(value), flush=True)
    result = {
        "schema": "p06-grade8-lower-height-selected-dual-probe-v1",
        "passed": True,
        "literal_row": [args.input_state, args.output],
        "radical_height": args.height,
        "right_q": [[right_state, right_factor]],
        "source_channels_checked": 47,
        "nonzero_source_values": values,
        "dual_supports": supports,
        "PBW_reverse_row": [[state, value] for state, value in reverse],
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (MANIFEST, GAMMA, fock.PBW, Path(__file__))},
        "scope": "Full-47 independent dual source response for one lower-radical Fock row. Ambient correction and selector admissibility remain separate.",
    }
    out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(out), values, flush=True)


if __name__ == "__main__":
    main()
