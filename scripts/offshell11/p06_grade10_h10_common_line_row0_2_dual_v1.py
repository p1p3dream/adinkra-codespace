#!/usr/bin/env python3
"""Exact full-PBW h10 row0 to2 on the h12/h14 source-jet kernel line."""

import hashlib
import json
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as fock
from p06_grade14_h8_q1_dual_target_probe import allowed_masks
from p06_grade10_h12_full21_row0_2_dual_independent_v1 import formal_source, transform


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
MANIFEST = BASE / "actual-image-curvature-fourform-grade10-full38-source-manifest.json"
LINE = BASE / "actual-image-curvature-fourform-grade10-h12-h14-common-jet-kernel-image-v1.json"
GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
OUT = BASE / "actual-image-curvature-fourform-grade10-h10-common-line-row0-2-dual-v1.json"
ACTIVE = ((0, 10), (8, 8), (9, 8), (24, 6), (33, 4), (36, 2))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    manifest, line = [json.loads(p.read_text()) for p in (MANIFEST, LINE)]
    assert manifest["passed"] and line["passed"]
    gamma_blob = GAMMA.read_bytes()
    assert gamma_blob[:8] == b"SQPGATE1"
    gamma = np.frombuffer(gamma_blob, dtype="<i2", count=11 * 32 * 32, offset=72).astype(np.int64).reshape(11, 32, 32)
    clifford = gamma[0] @ (gamma[1] + gamma[6])
    local = []
    for matrix in (np.eye(32, dtype=np.int64) + clifford,
                   np.eye(32, dtype=np.int64) - clifford):
        local.append([(int(matrix[i, i]), int(matrix[16 + i, i]),
                       int(matrix[i, 16 + i]), int(matrix[16 + i, 16 + i]))
                      for i in range(16)])
    values = {}
    entries = []
    for index, n in ACTIVE:
        item = manifest["ordered_columns"][index]
        degree = item["formal_degree"]
        unit = {}
        for mask in allowed_masks(32768, 2, degree):
            factor, target = fock.direct_term_action(mask, 32768)
            if factor:
                assert target == 2
                unit[mask] = -660 * factor
        split = transform(unit, local[0], n)
        dual = transform(split, local[1])
        formal = formal_source(item)
        numerator = sum(coefficient * dual.get(mask, 0)
                        for mask, coefficient in formal.items())
        divisor = 1 << (degree // 2 + 1)
        assert numerator % divisor == 0
        value = numerator // divisor
        values[index] = value
        entries.append({"index": index, "name": item["name"], "radical_degree": n,
                        "formal_degree": degree, "formal_support": len(formal),
                        "dual_support": len(dual), "raw_row_value": value})
        print(index, value, flush=True)
    responses = {}
    for sign in ("plus", "minus"):
        source = line["branches"][sign]["primitive_full38_source_line"]
        responses[sign] = sum(source[index] * value for index, value in values.items())
    result = {"schema": "p06-grade10-h10-common-line-row0-2-dual-v1",
              "passed": True, "unit_input_output": [0, 2], "source_rows": entries,
              "primitive_line_raw_target_response": responses,
              "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in
                               (MANIFEST, LINE, GAMMA, fock.PBW)},
              "scope": "One exact full-unfiltered-PBW h10 raw target row on the 1D common h12/h14 source-jet kernel, both branches. Same-row h9 ambient correction and independent source-jet audit remain separate; no selector inference from this raw row alone."}
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
