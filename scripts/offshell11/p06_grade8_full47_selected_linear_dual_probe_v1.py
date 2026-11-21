#!/usr/bin/env python3
"""Replay a literal or N0-null selected row against all 47 grade-eight channels."""

import argparse
import hashlib
import json
from fractions import Fraction
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as fock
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
    parser.add_argument("--output", type=int)
    parser.add_argument("--circuit", type=int)
    args = parser.parse_args()
    assert (args.output is None) != (args.circuit is None)
    if args.output is not None:
        terms = [(args.output, Fraction(1))]
        out = BASE / f"actual-image-curvature-fourform-grade8-h{args.height}-row0-{args.output}-full47-linear-dual-probe-v1.json"
        circuit_path = None
    else:
        assert args.height in (3, 5)
        circuit_path = BASE / ("actual-image-curvature-fourform-grade8-h3-three-primitive-n0-circuits-v1.json"
                               if args.height == 3 else
                               "actual-image-curvature-fourform-grade8-h5-seven-n0-circuits-v1.json")
        circuit_data = json.loads(circuit_path.read_text())
        assert circuit_data["passed"]
        assert 1 <= args.circuit <= len(circuit_data["circuits"])
        terms = [(int(output), Fraction(coefficient))
                 for output, coefficient in circuit_data["circuits"][args.circuit - 1]]
        out = BASE / f"actual-image-curvature-fourform-grade8-h{args.height}-circuit{args.circuit}-full47-linear-dual-probe-v1.json"
    assert not out.exists()
    manifest = json.loads(MANIFEST.read_text())
    assert manifest["passed"] and len(manifest["entries"]) == 47
    states, starts, sizes, offsets, matrix = fock.load_pbw()
    inverse = {state: i for i, state in enumerate(states)}
    for output, _ in terms:
        target = inverse[output]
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
        assert reverse == [(output, 660)]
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
        for output, coefficient in terms:
            for mask in allowed_masks(32768, output, degree):
                factor, actual_output = fock.direct_term_action(mask, 32768)
                if factor:
                    assert actual_output == output
                    unit[mask] = unit.get(mask, Fraction(0)) - 660 * coefficient * factor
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
        "schema": "p06-grade8-full47-selected-linear-dual-probe-v1",
        "passed": True,
        "selected_row": [[output, str(coefficient)] for output, coefficient in terms],
        "radical_height": args.height,
        "source_channels_checked": 47,
        "nonzero_source_values": values,
        "dual_supports": supports,
        "PBW_reverse_diagonal": 660,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (MANIFEST, GAMMA, fock.PBW, Path(__file__))
                         + ((circuit_path,) if circuit_path is not None else ())},
        "scope": "Full-47 source response on one selected input-zero Fock row or short real linear combination at one radical height. Ambient correction, C_sigma and selector ranks are separate.",
    }
    out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(out), values)


if __name__ == "__main__":
    main()
