#!/usr/bin/env python3
"""Independent two-rotor full-PBW dual for the grade-eight h5 row 0 to 296."""

import hashlib
import json
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as fock
from p06_grade14_h8_q1_dual_target_probe import allowed_masks
from p06_grade10_h12_full21_row0_2_dual_independent_v1 import formal_source, transform


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
MANIFEST = BASE / "actual-image-curvature-fourform-grade8-full47-source-manifest-v1.json"
OUTPUTS = BASE / "actual-image-curvature-fourform-grade8-h5-full12-input0-outputs-v1.json"
GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
OUT = BASE / "actual-image-curvature-fourform-grade8-h5-row0-296-dual-independent-v1.json"
INDICES = (8, 9, 10, 11, 12, 13, 29, 30, 31, 32, 40, 41)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    manifest, outputs = [json.loads(path.read_text()) for path in (MANIFEST, OUTPUTS)]
    assert manifest["passed"] and outputs["passed"]
    assert outputs["source_indices"] == list(INDICES)
    states, starts, sizes, offsets, matrix = fock.load_pbw()
    inverse = {state: i for i, state in enumerate(states)}
    target = inverse[296]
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
    assert reverse == [(296, 660)]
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
    duals = {}
    dual_supports = {}
    for degree in (16, 12, 8):
        unit = {}
        for mask in allowed_masks(32768, 296, degree):
            factor, output = fock.direct_term_action(mask, 32768)
            if factor:
                assert output == 296
                unit[mask] = -660 * factor
        split = transform(unit, local[0], 5)
        formal = transform(split, local[1])
        duals[degree] = formal
        dual_supports[str(degree)] = {"unit": len(unit), "split": len(split),
                                      "formal": len(formal)}
    values = []
    for index, produced in zip(INDICES, outputs["rows"]):
        assert produced["source_index"] == index
        item = manifest["entries"][index]
        degree = item["formal_degree"]
        source = formal_source(dict(item, theta_degree=item["theta"]))
        numerator = sum(value * duals[degree].get(mask, 0)
                        for mask, value in source.items())
        divisor = 1 << (degree // 2 + 1)
        assert numerator % divisor == 0
        value = numerator // divisor
        expected = dict(produced["full_output_numerator"]).get(296, 0)
        assert expected % produced["denominator"] == 0
        if value != expected // produced["denominator"]:
            print("dual mismatch", index, degree, value,
                  expected, produced["denominator"], flush=True)
        assert value == expected // produced["denominator"]
        values.append({"source_index": index, "value": value,
                       "formal_support": len(source), "degree": degree})
    assert all(row["value"] == 0 for row in values[:6])
    assert any(row["value"] for row in values[6:])
    report = {
        "schema": "p06-grade8-h5-row0-296-dual-independent-v1",
        "passed": True,
        "input": 0,
        "output": 296,
        "pbw_reverse": reverse,
        "dual_supports": dual_supports,
        "values": values,
        "input_sha256": {str(p.relative_to(ROOT)): sha(p)
                         for p in (MANIFEST, OUTPUTS, GAMMA, fock.PBW, Path(__file__))},
        "scope": "Independent two-rotor dual and direct monomial charge action for one full-output h3 row on all twelve first-height sources. Ambient N4+sN2+s^2N0 and C_sigma compatibility remain separate.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), [(x["source_index"], x["value"]) for x in values])


if __name__ == "__main__":
    main()
