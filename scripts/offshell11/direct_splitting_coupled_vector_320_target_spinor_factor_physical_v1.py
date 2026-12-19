#!/usr/bin/env python3
"""Complete physical frame for the eight target spinor-highest factors."""

from __future__ import annotations

import hashlib
import itertools
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

import direct_splitting_coupled_vector_320_transverse_form_frame_join_v1 as bridge
import direct_splitting_coupled_vector_320_gamma_trace_identity_v1 as operator
import direct_splitting_fourform330_scalar_gate as physical_even

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
EXTERNAL = BASE / "coupled_vector_320_target_external320_physical_v1.json"
FRAME = BASE / "coupled_vector_320_transverse_form_frame_join_v1.json"
OUT = BASE / "coupled_vector_320_target_spinor_factor_physical_v1.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    assert not OUT.exists()
    external = json.loads(EXTERNAL.read_text())
    frame = json.loads(FRAME.read_text())
    assert external["passed"] and frame["passed"]
    n = np.array([[complex(*z) for z in row] for row in
                  frame["vector_inverse_numerator"]], dtype=np.complex128)
    w = bridge.wedge3(n)
    triples = list(itertools.combinations(range(9), 3))
    triple_index = {triple: i for i, triple in enumerate(triples)}
    pairs = list(itertools.combinations(range(9), 2))

    def physical_map(kind, axes):
        if kind == "84":
            return [(44 + j, w[triple_index[tuple(axes)], j])
                    for j in range(84) if w[triple_index[tuple(axes)], j]]
        i, j = axes
        matrix = (2 * np.outer(n[i], n[i]) if i == j else
                  np.outer(n[i], n[j]) + np.outer(n[j], n[i]))
        result = [(k, matrix[k, k]) for k in range(8) if matrix[k, k]]
        result += [(8 + k, matrix[x, y]) for k, (x, y) in enumerate(pairs)
                   if matrix[x, y]]
        return result

    _, _, gamma, metric, _ = operator.frame()
    output = []
    trace_checks = tensor_reconstruction_checks = 0
    for line in external["lines"]:
        records = defaultdict(complex)
        original44 = defaultdict(lambda: np.zeros((9, 9), dtype=np.complex128))
        for kind, axes, axis, a, real, imag in line["records"]:
            value = complex(real, imag)
            for physical, factor in physical_map(kind, axes):
                records[(axis, a, physical)] += value * factor
            if kind == "44":
                i, j = axes
                original44[(axis, a)] += value * (
                    2 * np.outer(n[i], n[i]) if i == j else
                    np.outer(n[i], n[j]) + np.outer(n[j], n[i]))
        records = {key: value for key, value in records.items() if value}
        for (axis, a), matrix in original44.items():
            rebuilt = np.zeros((9, 9), dtype=np.complex128)
            for k, tensor in enumerate(physical_even.physical44()):
                coefficient = records.get((axis, a, k), 0)
                for (i, j), value in tensor.items():
                    rebuilt[i, j] += coefficient * value
            assert np.array_equal(rebuilt, matrix)
            tensor_reconstruction_checks += 81
        for physical in range(128):
            tensor = np.zeros((11, 32), dtype=np.complex128)
            for axis in range(11):
                for a in range(32):
                    tensor[axis, a] = records.get((axis, a, physical), 0)
            trace = sum((metric[axis] * gamma[axis] @ tensor[axis]
                         for axis in range(11)), np.zeros(32, dtype=np.complex128))
            assert not np.any(trace)
            trace_checks += 32
        saved = [[axis, a, physical, int(z.real), int(z.imag)]
                 for (axis, a, physical), z in sorted(records.items())]
        assert all(z.real == int(z.real) and z.imag == int(z.imag)
                   for z in records.values())
        output.append({"support": len(saved), "records": saved})
    report = {
        "schema": "coupled-vector-320-target-spinor-factor-physical-v1",
        "passed": True,
        "highest_lines": len(output),
        "support_counts": [x["support"] for x in output],
        "physical_11d_gamma_trace_scalar_checks": trace_checks,
        "physical44_tensor_reconstruction_cells": tensor_reconstruction_checks,
        "common_record_denominator": 16,
        "lines": output,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (EXTERNAL, FRAME, Path(bridge.__file__),
                          Path(operator.__file__), Path(physical_even.__file__),
                          Path(__file__))},
        "boundary": "Physical upper-vector-spinor 320 times physical 44+84 basis for all eight spinor-highest target factors. The source-target coupled operator coefficients, radical degree-one diagonal and DVR Smith valuations remain open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "supports": report["support_counts"],
                      "trace_checks": trace_checks}))


if __name__ == "__main__":
    main()
