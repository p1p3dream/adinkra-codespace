#!/usr/bin/env python3
"""Recompute only the valid grade18 h4 geometric target minor."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np

import p06_grade18_geometric_h4_preflight as pre
import p06_grade24_h3_f1_probe as pbw_api
from p06_curvature_fourform_grade24_selector_weight_preflight import form_source, sign
from p06_selector_n1_left16_grade22_overlap_independent_audit import ftr

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
OUT = P06 / "actual-image-curvature-fourform-grade18-h4-geometric-three-row-independent-audit.json"
RAW = P06 / "actual-image-curvature-fourform-grade18-h4-full-w1-w3-row-independent-audit.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def det3(x):
    (a, b, c), (d, e, f), (g, h, i) = x
    return a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)


def main():
    old = json.loads(RAW.read_text())
    assert old["raw_unit_fock_row_arithmetic_passed"] is True
    assert old["valid_selector_inference"] is False
    gamma = np.frombuffer(pbw_api.GAMMA.read_bytes(), dtype="<i2", count=11 * 32 * 32,
                          offset=72).astype(np.int64).reshape(11, 32, 32)
    charge = np.zeros((32, 32), dtype=np.int64)
    for i in range(32):
        charge[i, 31 - i] = sign(i)
    z = form_source(gamma, charge, (6, 7, 8, 9), 16)
    assert z == {(1 << 30) | (1 << 31): -16}
    rotor = np.eye(32, dtype=np.int64) + gamma[0] @ (gamma[1] + gamma[6])
    sources = [pre.rotor_transform(pre.lift(z, n), rotor, 64) for n in (4, 2, 0)]
    assert [len(x) for x in sources] == [4004, 364, 4]
    pbw = pbw_api.load_pbw()
    inverse = {state: i for i, state in enumerate(pbw[0])}
    kernel = json.loads(pre.JOIN.read_text())["branches"]["plus"]["integer_kernel_basis"]
    entries = []
    for input_state, output_state in ((54817, 26898), (5864, 27070), (27031, 5739)):
        primitive = [ftr(source, input_state, pbw, inverse).get(output_state, 0)
                     for source in sources]
        geometric = [sum(kernel[j][column] * primitive[k]
                         for k, column in enumerate((1, 3, 5))) for j in range(3)]
        entries.append({"input": input_state, "output": output_state,
                        "primitive": primitive, "geometric": geometric})
    assert entries == [{k: row[k] for k in ("input", "output", "primitive", "geometric")}
                       for row in old["rows"]]
    determinant = det3([entry["geometric"] for entry in entries])
    assert determinant == 450475082463609744865099776000
    report = {
        "schema": "p06-grade18-h4-geometric-three-row-independent-audit-v1",
        "passed": True,
        "common_parameter": "A'=w1 wedge (v2 wedge v3 wedge v4)",
        "operator_order": "graded right Q, then source T, then left Fhat",
        "rows": entries,
        "determinant": determinant,
        "source_supports": [len(x) for x in sources],
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                          for path in (RAW, pre.JOIN, pbw_api.PBW, pbw_api.GAMMA)},
        "scope": "Only the exact geometric K0/K1/K2 h4 target rows and rank3 minor are certified. No correction-space or selector inference is made here.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
