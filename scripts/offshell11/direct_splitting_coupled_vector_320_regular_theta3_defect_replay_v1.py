#!/usr/bin/env python3
"""Replay both null-direction theta-three defects via sparse regular D."""

from __future__ import annotations

import hashlib
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

import direct_splitting_coupled_vector_320_regular_dvr_derivatives_v1 as regular
import direct_splitting_fourform330_d1_320_null_lowtype as low
import direct_splitting_fourform330_d1_320_p_lift_obstruction as lift
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
LOW = BASE / "null320_lowtype.json"
ADAPTER = BASE / "coupled_vector_320_regular_theta2_adapter_v1.json"
OUT = BASE / "coupled_vector_320_regular_theta3_defect_replay_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def gaussian(value):
    re, im = int(value.real), int(value.imag)
    assert value == complex(re, im)
    return (re, im)


def direct(source, gamma, c, metric, dual, half):
    output = defaultdict(complex)
    for axes, jmatrix in source.items():
        _, raw = jet.matrices(gamma, c, metric, axes)
        projected, _ = jet.project(raw, dual, metric)
        by_beta = [[] for _ in range(32)]
        for axis in range(11):
            for alpha in range(32):
                for beta in np.flatnonzero(projected[axis][alpha]):
                    by_beta[int(beta)].append((axis, alpha,
                                               projected[axis][alpha, beta]))
        for i in range(32):
            for j in range(i + 1, 32):
                coefficient = -jmatrix[i, j]
                if not coefficient:
                    continue
                mask = (1 << i) | (1 << j)
                for beta, entries in enumerate(by_beta):
                    if not entries:
                        continue
                    for target, derivative in regular.action(beta, mask,
                                                             half).items():
                        if target.bit_count() != 3:
                            continue
                        triple = tuple(k for k in range(32)
                                       if target & (1 << k))
                        for axis, alpha, value in entries:
                            output[(axis, alpha, triple)] += (
                                coefficient * derivative * value)
    return {key: gaussian(value) for key, value in output.items() if value}


def main():
    assert not OUT.exists()
    saved = json.loads(LOW.read_text())
    assert saved["passed"] and json.loads(ADAPTER.read_text())["passed"]
    g, c, h = scalar.frame()
    gamma = [g[1] + g[6], g[1] - g[6]] + h
    metric = [1, -1] + [1] * 9
    dual = [c @ matrix @ (-c) for matrix in gamma]
    channels = low.channel_sources(g, c, h)
    reports = []
    for line, coefficients in enumerate(saved["kernel_basis"]):
        source = lift.source_matrices(channels, coefficients)
        for axis, name in ((1, "v1"), (6, "w1")):
            half = -c @ g[axis]
            actual = direct(source, gamma, c, metric, dual, half)
            _, expected = lift.defect(source, gamma, c, metric,
                                      dual, c @ g[axis])
            assert actual == expected
            reports.append({"line": line, "momentum": name,
                            "complete_nonzero_theta3_target_cells":
                            len(actual), "exact_match": True})
    result = {
        "schema": "coupled-vector-320-regular-theta3-defect-replay-v1",
        "passed": True,
        "replays": reports,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (LOW, ADAPTER, Path(regular.__file__),
                                      Path(low.__file__), Path(lift.__file__),
                                      Path(jet.__file__), Path(scalar.__file__),
                                      Path(__file__))},
        "boundary": "Complete first momentum defects of two theta-two symbols in both null directions. No theta-four correction replay, full source kernel, Fhat image or intrinsic low-type lattice.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)),
                      "sha256": sha(OUT), "replays": reports}))


if __name__ == "__main__":
    main()
