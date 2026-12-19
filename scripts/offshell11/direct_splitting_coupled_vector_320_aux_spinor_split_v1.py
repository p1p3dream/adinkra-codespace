#!/usr/bin/env python3
"""Exact 352=320+32 Clifford split for the coupled auxiliary-spinor source."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np

import direct_splitting_fourform330_scalar_gate as scalar

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_aux_spinor_split_v1.json"
TRACE = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_gamma_trace_identity_v1.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    assert not OUT.exists()
    assert json.loads(TRACE.read_text())["passed"]
    g, c, h = scalar.frame()
    gamma = [g[1] + g[6], g[1] - g[6]] + h
    metric = [1, -1] + [1] * 9
    dual = [c @ x @ (-c) for x in gamma]
    insertion = np.vstack(dual)
    contraction = np.hstack([metric[a] * dual[a] for a in range(11)])
    spinor_id = np.eye(32, dtype=complex)
    vector_id = np.eye(352, dtype=complex)
    assert insertion.shape == (352, 32) and contraction.shape == (32, 352)
    assert np.array_equal(contraction @ insertion, 11 * spinor_id)
    projected = 11 * vector_id - insertion @ contraction
    assert np.array_equal(projected @ insertion, np.zeros((352, 32), dtype=complex))
    assert np.array_equal(contraction @ projected, np.zeros((32, 352), dtype=complex))
    assert np.array_equal(projected @ projected, 11 * projected)
    assert np.array_equal(projected + insertion @ contraction, 11 * vector_id)
    wrong = 10 * vector_id - insertion @ contraction
    assert not np.array_equal(wrong @ insertion, np.zeros((352, 32), dtype=complex))
    report = {
        "schema": "coupled-vector-320-aux-spinor-split-v1",
        "passed": True,
        "vector_spinor_dimension": 352,
        "gamma_trace_dimension": 32,
        "gamma_traceless_dimension": 320,
        "identities": ["tau gamma=11 I32", "P gamma=0", "tau P=0",
                       "P^2=11 P", "P+gamma tau=11 I352"],
        "wrong_ten_coefficient_mutation_detected": True,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (TRACE, scalar.cd.GAMMA,
                                      Path(scalar.__file__), Path(__file__))},
        "boundary": "Exact constant Clifford split. It proves the auxiliary-spinor presentation algebraically but not source syzygies, image support, gauge descent, or off-shell closure.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "split": [320, 32]}))


if __name__ == "__main__":
    main()
