#!/usr/bin/env python3
"""Full 330-form gamma-trace decomposition of the coupled parent source map."""

from __future__ import annotations

import hashlib
import itertools
import json
from pathlib import Path

import numpy as np

import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_gamma_trace_identity_v1.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def frame():
    g, c, h = scalar.frame()
    gamma = [g[1] + g[6], g[1] - g[6]] + h
    metric = [1, -1] + [1] * 9
    dual = [c @ x @ (-c) for x in gamma]
    return g, c, gamma, metric, dual


def main() -> None:
    assert not OUT.exists()
    _, c, gamma, metric, dual = frame()
    count = 0
    trace_checks = projected_checks = 0
    first = None
    for ext in itertools.combinations(range(11), 4):
        b, raw = jet.matrices(gamma, c, metric, ext)
        assert np.array_equal(b.T, -b)
        trace = sum((metric[a] * dual[a] @ raw[a] for a in range(11)),
                    np.zeros((32, 32), dtype=complex))
        assert np.array_equal(trace, 4 * b)
        projected, saved_trace = jet.project(raw, dual, metric)
        assert np.array_equal(saved_trace, trace)
        for axis in range(11):
            assert np.array_equal(projected[axis], 11 * raw[axis] - 4 * dual[axis] @ b)
            projected_checks += 1
        if first is None:
            first = {
                "external_fourform_axes": list(ext),
                "B_nonzero": int(np.count_nonzero(b)),
                "trace_nonzero": int(np.count_nonzero(trace)),
                "wrong_five_coefficient_detected": not np.array_equal(trace, 5 * b),
            }
        trace_checks += 1
        count += 1
    assert count == trace_checks == 330 and projected_checks == 3630
    assert first and first["wrong_five_coefficient_detected"]
    report = {
        "schema": "coupled-vector-320-gamma-trace-identity-v1",
        "passed": True,
        "all_fourform_channels": count,
        "exact_gamma_trace_checks": trace_checks,
        "exact_projected_axis_checks": projected_checks,
        "identity": "Gamma^a u_a(A)=4 B(A), B=C Gamma4; P320 u_a=11 u_a-4 Gamma_a B",
        "coupled_equation_rewrite": "P320(u(A)+D Uv)=0 iff 11(u_a+D Uv_a)=Gamma_a(4 B D A+Gamma^b D Uv_b)",
        "first_channel_canary": first,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (jet.cd.GAMMA, Path(jet.__file__),
                                      Path(scalar.__file__), Path(__file__))},
        "boundary": "Exact 330-channel Clifford identity. Does not solve the coupled equation, prove scalar image support, or establish an off-shell complex.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "fourforms": count, "axis_checks": projected_checks}))


if __name__ == "__main__":
    main()
