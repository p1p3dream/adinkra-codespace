#!/usr/bin/env python3
"""Exact first h6 right-Q target for the h4-surviving geometric line."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np

import p06_grade18_geometric_h4_preflight as h4
import p06_grade24_h3_f1_probe as base
from p06_curvature_fourform_grade24_selector_weight_preflight import form_source, sign
from p06_grade22_common_parameter_selector_preflight import right_ftr

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
JOIN = BASE / "actual-image-curvature-fourform-grade18-full-eight-stream-rank.json"
JETS = BASE / "actual-image-curvature-fourform-grade18-geometric-common-parameter-jets.json"
H4 = BASE / "actual-image-curvature-fourform-grade18-geometric-h4-preflight.json"
OUT = BASE / "actual-image-curvature-fourform-grade18-geometric-h6-preflight.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    join = json.loads(JOIN.read_text())
    jets = json.loads(JETS.read_text())
    h4_receipt = json.loads(H4.read_text())
    assert join["passed"] and jets["passed"] and h4_receipt["passed"]
    assert h4_receipt["tested_block_kernel"] == [-1176, 701, 888]
    basis = join["branches"]["plus"]["integer_kernel_basis"]
    line = [sum(h4_receipt["tested_block_kernel"][j] * basis[j][i] for j in range(3))
            for i in range(8)]
    assert line == [12545, 6552, -78923, -91728, 355407, 3151512, 0, 0]

    gamma = np.frombuffer(base.GAMMA.read_bytes(), dtype="<i2", count=11 * 32 * 32,
                          offset=72).astype(np.int64).reshape(11, 32, 32)
    charge = np.zeros((32, 32), dtype=np.int64)
    for a in range(32):
        charge[a, 31 - a] = sign(a)
    b3 = form_source(gamma, charge, (7, 8, 9), 8)
    sources = [h4.lift(b3, power) for power in (5, 3, 1)]
    assert [len(source) for source in sources] == [4004, 728, 28]
    forward = np.eye(32, dtype=np.int64) + gamma[0] @ (gamma[1] + gamma[6])
    unit = [h4.rotor_transform(source, forward, 64) for source in sources]
    assert [len(source) for source in unit] == [4004, 728, 28]
    pbw = base.load_pbw()
    inverse = {state: index for index, state in enumerate(pbw[0])}
    weights = [line[i] for i in (0, 2, 4)]
    selected = {}
    for state in (54817, 5864):
        outputs = [right_ftr(source, state, pbw, inverse)[1] for source in unit]
        targets = set().union(*(set(output) for output in outputs))
        combined = {target: sum(weights[i] * outputs[i].get(target, 0) for i in range(3))
                    for target in targets}
        selected[str(state)] = sorted((target, value) for target, value in combined.items() if value)
    assert selected["54817"] == [(26898, 5490848563200), (38433, -5490848563200)]
    assert selected["5864"] == []
    _, q1, _, _ = right_ftr(unit[0], 54817, pbw, inverse)
    assert q1[26898] != 0
    receipt = {
        "schema": "p06-grade18-geometric-h6-preflight-v1",
        "passed": True,
        "source_line_eight_columns": line,
        "h6_source_column_order": ["q1-theta20-00100", "q3-theta24-00100",
                                   "q5-theta28-00100"],
        "h6_coefficients": weights,
        "common_parameter": jets["parameter"],
        "source_scale": "2*T(A') and common unit rotor scale64",
        "formal_source_supports": [len(source) for source in sources],
        "unit_source_supports": [len(source) for source in unit],
        "right_Q_order": "Fhat left times T times radical right",
        "selected_F_T_right_r": selected,
        "q1_coefficient_plus_one_mutation_delta_at_54817_to_26898": q1[26898],
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (JOIN, JETS, H4, base.GAMMA, base.PBW)},
        "scope": "Exact h6 target for the one geometric line surviving two h4 rows. This is not a selector obstruction until the complete h5 constrained correction image, or an independent correction-free h4 row, is checked.",
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
