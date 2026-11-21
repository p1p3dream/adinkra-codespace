#!/usr/bin/env python3
"""Join target 320 spinor-highest factors to physical upper-vector coordinates."""

from __future__ import annotations

import hashlib
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

import p06_grade24_h3_type768_highest_gate as spin
import p06_grade24_h3_type768_physical_source as physical
import direct_splitting_coupled_vector_320_gamma_trace_identity_v1 as operator

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
HIGHEST = BASE / "coupled_vector_320_target_spinor_factor_highest_v1.json"
OUT = BASE / "coupled_vector_320_target_external320_physical_v1.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def vector_options(v: int, wrong_null: bool = False):
    if v < 9:
        return [(j + 2, value) for j, value in physical.vector_numerators(v)]
    sign = -1 if v == 9 else 1
    return [(0, 1), (1, -sign if wrong_null else sign)]


def main() -> None:
    assert not OUT.exists()
    highest = json.loads(HIGHEST.read_text())
    assert highest["passed"] and sha(physical.PHYS) == physical.PHYS_SHA
    phase, _ = spin.phase_adapter(spin.read_gamma())
    _, _, gamma, metric, _ = operator.frame()

    def transform(basis, wrong_null=False):
        full = defaultdict(complex)
        for v, copy, a, kind, axes, coefficient in basis:
            for axis, value in vector_options(v, wrong_null):
                full[(kind, tuple(axes), axis, 16 * copy + a)] += (
                    coefficient * phase[a] * value)
        return {key: value for key, value in full.items() if value}

    outputs = []
    trace_checks = 0
    for basis in highest["basis"]:
        full = transform(basis)
        groups = sorted({(kind, axes) for kind, axes, _, _ in full})
        for kind, axes in groups:
            tensor = np.zeros((11, 32), dtype=np.complex128)
            for axis in range(11):
                for a in range(32):
                    tensor[axis, a] = full.get((kind, axes, axis, a), 0)
            trace = sum((metric[axis] * gamma[axis] @ tensor[axis]
                         for axis in range(11)), np.zeros(32, dtype=np.complex128))
            assert not np.any(trace)
            trace_checks += 32
        records = [[kind, list(axes), axis, a, int(value.real), int(value.imag)]
                   for (kind, axes, axis, a), value in sorted(full.items())]
        assert all(full_value.real == int(full_value.real) and
                   full_value.imag == int(full_value.imag) for full_value in full.values())
        outputs.append({"physical_tensor_groups": len(groups),
                        "record_support": len(records), "records": records})
    wrong = transform(highest["basis"][4], wrong_null=True)
    assert wrong != transform(highest["basis"][4])
    wrong_trace_nonzero = 0
    for kind, axes in {(kind, axes) for kind, axes, _, _ in wrong}:
        tensor = np.zeros((11, 32), dtype=np.complex128)
        for axis in range(11):
            for a in range(32):
                tensor[axis, a] = wrong.get((kind, axes, axis, a), 0)
        wrong_trace_nonzero += int(np.count_nonzero(sum(
            (metric[axis] * gamma[axis] @ tensor[axis] for axis in range(11)),
            np.zeros(32, dtype=np.complex128))))
    assert wrong_trace_nonzero > 0
    report = {
        "schema": "coupled-vector-320-target-external320-physical-v1",
        "passed": True,
        "highest_lines": len(outputs),
        "record_support_counts": [x["record_support"] for x in outputs],
        "physical_tensor_groups": [x["physical_tensor_groups"] for x in outputs],
        "physical_11d_gamma_trace_scalar_checks": trace_checks,
        "external_upper_vector_denominator": 2,
        "null_variance_rule": "Abstract null vector 9 maps to orthonormal upper-vector (e0-e1)/2 and 10 to (e0+e1)/2. The opposite covariant choice fails the full physical gamma trace.",
        "wrong_null_variance_mutation_detected": True,
        "wrong_null_variance_trace_nonzero": wrong_trace_nonzero,
        "lines": outputs,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (HIGHEST, physical.PHYS, physical.JOIN, Path(physical.__file__),
                          Path(spin.__file__), Path(operator.__file__), Path(__file__))},
        "boundary": "Exact upper-vector physical 320 frame and full 11D gamma trace for all eight target factor highest lines, retaining abstract physical44/84 labels. Physical even-factor conversion, source-target operator pairing and DVR valuations remain open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "supports": report["record_support_counts"],
                      "trace_checks": trace_checks}))


if __name__ == "__main__":
    main()
