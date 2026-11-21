#!/usr/bin/env python3
"""Physical frame for degree-four five even highest factors on both sides."""

from __future__ import annotations

import hashlib
import itertools
import json
import struct
from collections import defaultdict
from pathlib import Path

import numpy as np

import direct_splitting_coupled_vector_320_gamma_trace_identity_v1 as operator
import direct_splitting_coupled_vector_320_source_spinor_factor_physical_v1 as source_frame
import direct_splitting_coupled_vector_320_target_external320_physical_v1 as target_frame
import direct_splitting_coupled_vector_320_transverse_form_frame_join_v1 as bridge
import direct_splitting_fourform330_scalar_gate as physical_even
import p06_grade24_h3_type768_highest_gate as spinor
import p06_grade24_h3_type768_physical_source as physical


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
HIGHEST = BASE / "coupled_vector_320_even_factor_degree4_highest_v1.json"
FRAME = BASE / "coupled_vector_320_transverse_form_frame_join_v1.json"
OUT = BASE / "coupled_vector_320_even_factor_degree4_physical_v1.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def gaussian(raw) -> np.ndarray:
    return np.array([[complex(*z) for z in row] for row in raw])


def main() -> None:
    assert not OUT.exists()
    highest = json.loads(HIGHEST.read_text())
    frame = json.loads(FRAME.read_text())
    assert highest["passed"] and frame["passed"]
    n = gaussian(frame["vector_inverse_numerator"])
    w = bridge.wedge3(n)
    triples = list(itertools.combinations(range(9), 3))
    triple_index = {triple: i for i, triple in enumerate(triples)}
    pairs = list(itertools.combinations(range(9), 2))
    even_basis = physical_even.physical44()

    def even_options(kind: str, axes):
        if kind == "84":
            return [(44 + j, w[triple_index[tuple(axes)], j])
                    for j in range(84) if w[triple_index[tuple(axes)], j]]
        i, j = axes
        matrix = (2 * np.outer(n[i], n[i]) if i == j else
                  np.outer(n[i], n[j]) + np.outer(n[j], n[i]))
        return ([(k, matrix[k, k]) for k in range(8) if matrix[k, k]]
                + [(8 + k, matrix[a, b]) for k, (a, b) in enumerate(pairs)
                   if matrix[a, b]])

    source_output = []
    for block in highest["source"]:
        lines = []
        for line in block["basis"]:
            records = defaultdict(complex)
            for kind, axes, p_kind, p_axes, value in line:
                for ext_axes, ext_value in source_frame.exterior_numerators(
                        kind, tuple(axes)).items():
                    for physical_index, physical_value in even_options(p_kind,
                                                                       p_axes):
                        records[(kind, ext_axes, physical_index)] += (
                            value * ext_value * physical_value)
            records = {key: value for key, value in records.items() if value}
            assert all(z.real == int(z.real) and z.imag == int(z.imag)
                       for z in records.values())
            saved = [[kind, list(axes), physical_index,
                      int(value.real), int(value.imag)]
                     for (kind, axes, physical_index), value in sorted(records.items())]
            lines.append({"support": len(saved), "records": saved})
        source_output.append({"weight_doubled": block["weight_doubled"],
                              "lines": lines})

    phases, _ = spinor.phase_adapter(spinor.read_gamma())
    raw_inv = np.array(struct.unpack_from("<2048q", physical.JOIN.read_bytes(),
                                          176)).reshape(32, 32, 2)
    inv = raw_inv[..., 0] + 1j * raw_inv[..., 1]
    gamma = np.array(struct.unpack_from("<11264b", physical.PHYS.read_bytes(),
                                        16392)).reshape(11, 32, 32)
    hspin = gamma[2:, 16:, 16:]
    reps = np.array(struct.unpack_from("<149248i", physical.REPS.read_bytes(),
                                       2120)).reshape(583, 256)
    reconstruct = np.array([reps[231 + (j + 2) * 32 + (a + 16), 128:256]
                            for j in range(9) for a in range(16)])
    _, c, _, metric, dual = operator.frame()
    target_output = []
    reconstruction_checks = trace_checks = 0
    for block in highest["target"]:
        lines = []
        for line in block["basis"]:
            full = defaultdict(complex)
            for v, copy, a, u, b, value in line:
                for axis, external_value in target_frame.vector_options(v):
                    for j, physical_value in physical.vector_numerators(u):
                        for beta in range(16):
                            z = inv[16 + beta, b]
                            if z:
                                full[(axis, 16 * copy + a, j, beta)] += (
                                    value * phases[a] * external_value
                                    * phases[b] * physical_value * z)
            full = {key: z for key, z in full.items() if z}
            groups = {(axis, alpha) for axis, alpha, _, _ in full}
            for axis, alpha in groups:
                vector = np.array([full.get((axis, alpha, j, beta), 0)
                                   for j in range(9) for beta in range(16)])
                assert np.array_equal(reconstruct @ vector[:128], vector)
                reconstruction_checks += 144
                assert all(sum(hspin[j, a, beta] * vector[j * 16 + beta]
                               for j in range(9) for beta in range(16)) == 0
                           for a in range(16))
                trace_checks += 16
            primal = defaultdict(complex)
            for (axis, alpha, j, beta), value in full.items():
                if j < 8:
                    primal[(axis, alpha, j * 16 + beta)] += value
            projected = defaultdict(complex)
            for (axis, alpha, physical_index), value in primal.items():
                for output in range(32):
                    if c[output, alpha]:
                        projected[(axis, output, physical_index)] += (
                            c[output, alpha] * value)
            projected = {key: z for key, z in projected.items() if z}
            for physical_index in range(128):
                tensor = np.zeros((11, 32), dtype=np.complex128)
                for (axis, alpha, idx), value in projected.items():
                    if idx == physical_index:
                        tensor[axis, alpha] = value
                trace = sum((metric[axis] * dual[axis] @ tensor[axis]
                             for axis in range(11)),
                            np.zeros(32, dtype=np.complex128))
                assert not np.any(trace)
                trace_checks += 32
            assert all(z.real == int(z.real) and z.imag == int(z.imag)
                       for z in projected.values())
            saved = [[axis, alpha, physical_index,
                      int(z.real), int(z.imag)]
                     for (axis, alpha, physical_index), z in
                     sorted(projected.items())]
            lines.append({"support": len(saved), "records": saved})
        target_output.append({"weight_doubled": block["weight_doubled"],
                              "lines": lines})
    report = {
        "schema": "coupled-vector-320-even-factor-degree4-physical-v1",
        "passed": True,
        "source": source_output,
        "target": target_output,
        "physical128_reconstruction_checks": reconstruction_checks,
        "physical_gamma_trace_checks": trace_checks,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (HIGHEST, FRAME, physical.PHYS, physical.JOIN,
                          physical.REPS, Path(bridge.__file__),
                          Path(source_frame.__file__),
                          Path(target_frame.__file__),
                          Path(operator.__file__), Path(__file__))},
        "boundary": "Physical source and projected-target highest bases for degree-four five even factor types, with internal 128 reconstruction and dual gamma trace checked. The active-factor operator coefficients, radical Clebsch pairing, regular-DVR matrix and Smith valuation remain open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "source_supports": [[x["support"] for x in b["lines"]]
                                          for b in source_output],
                      "target_supports": [[x["support"] for x in b["lines"]]
                                          for b in target_output],
                      "trace_checks": trace_checks}))


if __name__ == "__main__":
    main()
