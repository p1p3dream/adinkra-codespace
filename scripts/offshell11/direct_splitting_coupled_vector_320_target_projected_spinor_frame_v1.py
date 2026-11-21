#!/usr/bin/env python3
"""Conjugate the target spinor index into the P320 dual-gamma frame."""

from __future__ import annotations

import hashlib
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

import direct_splitting_coupled_vector_320_gamma_trace_identity_v1 as operator

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
PRIMAL = BASE / "coupled_vector_320_target_spinor_factor_physical_v1.json"
OUT = BASE / "coupled_vector_320_target_projected_spinor_frame_v1.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    assert not OUT.exists()
    primal = json.loads(PRIMAL.read_text())
    assert primal["passed"]
    _, c, gamma, metric, dual = operator.frame()
    assert np.array_equal(c @ (-c), np.eye(32))
    output = []
    checks = 0
    for line in primal["lines"]:
        transformed = defaultdict(complex)
        for axis, spinor, physical_even, real, imag in line["records"]:
            for row in range(32):
                if c[row, spinor]:
                    transformed[(axis, row, physical_even)] += (
                        c[row, spinor] * complex(real, imag))
        transformed = {key: value for key, value in transformed.items() if value}
        for physical_even in range(128):
            tensor = np.zeros((11, 32), dtype=np.complex128)
            for axis in range(11):
                for a in range(32):
                    tensor[axis, a] = transformed.get((axis, a, physical_even), 0)
            trace = sum((metric[axis] * dual[axis] @ tensor[axis]
                         for axis in range(11)), np.zeros(32, dtype=np.complex128))
            assert not np.any(trace)
            checks += 32
        records = [[axis, a, physical_even, int(z.real), int(z.imag)]
                   for (axis, a, physical_even), z in sorted(transformed.items())]
        assert all(z.real == int(z.real) and z.imag == int(z.imag)
                   for z in transformed.values())
        output.append({"support": len(records), "records": records})
    report = {
        "schema": "coupled-vector-320-target-projected-spinor-frame-v1",
        "passed": True,
        "highest_lines": len(output),
        "support_counts": [x["support"] for x in output],
        "physical_dual_gamma_trace_scalar_checks": checks,
        "spinor_frame": "The physical charge matrix C maps ordinary-gamma-traceless target spinors to the dual-gamma-traceless P320 output frame: Gamma_dual=C Gamma C^-1.",
        "lines": output,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (PRIMAL, operator.scalar.cd.GAMMA,
                          Path(operator.__file__), Path(__file__))},
        "boundary": "Exact physical target 320 frame for the projected operator, including correct dual-spinor variance. The coupled 8-by-5 entries and regular-DVR valuation remain open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "supports": report["support_counts"], "trace_checks": checks}))


if __name__ == "__main__":
    main()
