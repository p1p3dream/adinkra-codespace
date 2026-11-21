#!/usr/bin/env python3
"""Join the five source spinor-highest factors to physical orthonormal tensors."""

from __future__ import annotations

import hashlib
import itertools
import json
import struct
from collections import defaultdict
from pathlib import Path

import numpy as np

import p06_grade24_h3_type768_highest_gate as spin
import p06_grade24_h3_type768_physical_source as physical
import direct_splitting_coupled_vector_320_morita_source_scalar_n0_v1 as source0

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
HIGHEST = BASE / "coupled_vector_320_source_spinor_factor_highest_v1.json"
OUT = BASE / "coupled_vector_320_source_spinor_factor_physical_v1.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def choices(axis: int):
    if axis < 9:
        return [(j + 2, z) for j, z in physical.vector_numerators(axis)]
    return [(0, 1), (1, 1 if axis == 9 else -1)]


def exterior_numerators(kind: str, axes: tuple[int, ...]):
    result = defaultdict(complex)
    for picked in itertools.product(*(choices(axis) for axis in axes)):
        orth = [axis for axis, _ in picked]
        orientation = source0.sign(tuple(orth)) if kind == "form" else 1
        if not orientation:
            continue
        value = complex(orientation)
        for _, coefficient in picked:
            value *= coefficient
        result[tuple(sorted(orth))] += value
    return {key: value for key, value in result.items() if value}


def main() -> None:
    assert not OUT.exists()
    high = json.loads(HIGHEST.read_text())
    assert high["passed"]
    for path, digest in ((physical.PHYS, physical.PHYS_SHA),
                         (physical.JOIN, physical.JOIN_SHA),
                         (physical.REPS, physical.REPS_SHA)):
        assert sha(path) == digest
    phase, _ = spin.phase_adapter(spin.read_gamma())
    flat = np.array(struct.unpack_from("<2048q", physical.JOIN.read_bytes(), 176),
                    dtype=np.int64).reshape(32, 32, 2)
    inverse = flat[:, :, 0] + 1j * flat[:, :, 1]
    gamma_flat = np.array(struct.unpack_from("<11264b", physical.PHYS.read_bytes(), 16392),
                          dtype=np.int64).reshape(11, 32, 32)
    hp = gamma_flat[2:11, 16:, 16:]
    reps = np.array(struct.unpack_from("<149248i", physical.REPS.read_bytes(), 2120),
                    dtype=np.int64).reshape(583, 256)
    reconstruct = np.array([reps[231 + (j + 2) * 32 + (a + 16), 128:256]
                            for j in range(9) for a in range(16)])
    assert np.array_equal(reconstruct[:128], np.eye(128, dtype=np.int64))
    outputs = []
    trace_checks = reconstruction_checks = 0
    for basis in high["basis"]:
        full = defaultdict(complex)
        for kind, raw_axes, v, a, coefficient in basis:
            ext = exterior_numerators(kind, tuple(raw_axes))
            for orth_axes, ext_value in ext.items():
                for j, v_value in physical.vector_numerators(v):
                    for beta in range(16):
                        spin_value = inverse[16 + beta, a]
                        if spin_value:
                            full[(kind, orth_axes, j, beta)] += (
                                coefficient * ext_value * v_value *
                                phase[a] * spin_value)
        full = {key: value for key, value in full.items() if value}
        groups = sorted({(kind, axes) for kind, axes, _, _ in full})
        free = []
        for kind, axes in groups:
            vector = np.array([full.get((kind, axes, j, beta), 0)
                               for j in range(9) for beta in range(16)])
            assert np.array_equal(reconstruct @ vector[:128], vector)
            reconstruction_checks += 144
            for alpha in range(16):
                assert sum(hp[j, alpha, beta] * vector[j * 16 + beta]
                           for j in range(9) for beta in range(16)) == 0
                trace_checks += 1
            for j in range(8):
                for beta in range(16):
                    z = full.get((kind, axes, j, beta), 0)
                    if z:
                        assert z.real == int(z.real) and z.imag == int(z.imag)
                        free.append([kind, list(axes), j * 16 + beta,
                                     int(z.real), int(z.imag)])
        outputs.append({"free_support": len(free), "physical_tensor_groups": len(groups),
                        "free_records": free})
    report = {
        "schema": "coupled-vector-320-source-spinor-factor-physical-v1",
        "passed": True,
        "highest_lines": len(outputs),
        "free_support_counts": [x["free_support"] for x in outputs],
        "physical_tensor_groups": [x["physical_tensor_groups"] for x in outputs],
        "physical_gamma_trace_checks": trace_checks,
        "physical128_reconstruction_checks": reconstruction_checks,
        "normalization": "Each external orthonormal vector contributes a numerator over 2; the abstract physical128 vector-spinor contributes a numerator over 4. Thus form records have denominator 64 and vector records denominator 8. The saved records are exact Gaussian numerators.",
        "lines": outputs,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (HIGHEST, physical.PHYS, physical.JOIN, physical.REPS,
                          Path(physical.__file__), Path(spin.__file__),
                          Path(source0.__file__), Path(__file__))},
        "boundary": "Physical orthonormal external-tensor and free physical128 coordinates for five source spinor-highest factors. The target factor, coupled operator entries and DVR valuations remain open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "supports": report["free_support_counts"],
                      "trace_checks": trace_checks}))


if __name__ == "__main__":
    main()
