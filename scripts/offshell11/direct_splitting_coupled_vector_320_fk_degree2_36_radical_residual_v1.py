#!/usr/bin/env python3
"""Exact radical degree-raising 320 residual of the first degree-two scalar."""

from __future__ import annotations

import hashlib
import itertools
import json
import struct
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

import direct_splitting_coupled_vector_320_gamma_trace_identity_v1 as operator
import direct_splitting_coupled_vector_320_source_spinor_factor_physical_v1 as source_frame
import direct_splitting_coupled_vector_320_transverse_form_frame_join_v1 as bridge
import p06_grade24_h3_type768_highest_gate as spinor


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
SOURCE = BASE / "coupled_vector_320_fk_degree2_36_scalar_kernel_v1.json"
FORM = BASE / "coupled_vector_320_transverse_form_frame_join_v1.json"
CHARGE = BASE / "coupled_vector_320_fk_radical_charge_split_v1.json"
OUT = BASE / "coupled_vector_320_fk_degree2_36_radical_residual_v1.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    assert not OUT.exists()
    source = json.loads(SOURCE.read_text())
    form = json.loads(FORM.read_text())
    charge = json.loads(CHARGE.read_text())
    assert source["passed"] and form["passed"] and charge["passed"]
    n = np.array([[complex(*z) for z in row]
                  for row in form["vector_inverse_numerator"]])
    w = bridge.wedge3(n)
    triples = list(itertools.combinations(range(9), 3))
    triple_index = {t: i for i, t in enumerate(triples)}
    physical_options = {i: [(j, z) for j, z in enumerate(w[i]) if z]
                        for i in range(84)}
    physical_source = defaultdict(complex)
    for kind, axes, physical_kind, physical_axes, radical_pair, value in (
            source["primitive_scalar_coefficients"]):
        assert physical_kind == "84" and all(axis < 9 for axis in axes)
        external = source_frame.exterior_numerators(kind, tuple(axes))
        physical = physical_options[triple_index[tuple(physical_axes)]]
        formal_pair = tuple(sorted((15 - radical_pair[0],
                                    15 - radical_pair[1])))
        for external_axes, external_value in external.items():
            for physical_index, physical_value in physical:
                # The abstract spinor-to-formal radical map is minus the
                # reversed index. On an exterior pair this gives one minus.
                physical_source[(kind, external_axes, physical_index,
                                 formal_pair)] += (
                    -value * (8 if kind == "vector" else 1)
                    * external_value * physical_value)
    physical_source = {key: z for key, z in physical_source.items() if z}
    assert len(physical_source) == 12096
    _, c, gamma, metric, dual = operator.frame()
    zero = np.zeros((32, 32), dtype=np.complex128)
    cache = {}

    def projected(kind: str, axes: tuple[int, ...]):
        key = (kind, axes)
        if key not in cache:
            if kind == "form":
                _, raw = operator.jet.matrices(gamma, c, metric, axes)
            else:
                raw = [zero.copy() for _ in range(11)]
                raw[axes[0]] = c.astype(np.complex128)
            matrices, _ = operator.jet.project(raw, dual, metric)
            by_beta = [[] for _ in range(16)]
            for axis, matrix in enumerate(matrices):
                for beta in range(16):
                    for alpha in np.flatnonzero(matrix[:, beta]):
                        by_beta[beta].append((axis, int(alpha),
                                              matrix[alpha, beta]))
            cache[key] = by_beta
        return cache[key]

    phase, _ = spinor.phase_adapter(spinor.read_gamma())
    residual = defaultdict(complex)
    mutation_delta = defaultdict(complex)
    contributions = 0
    for (kind, axes, physical_index, pair), value in physical_source.items():
        projected_by_beta = projected(kind, axes)
        for beta in range(16):
            radical = 15 - beta
            if radical in pair:
                continue
            result_triple = tuple(sorted((radical, *pair)))
            orientation = (-1) ** sum(radical > old for old in pair)
            coefficient = value * (-phase[beta]) * orientation
            for axis, alpha, matrix_value in projected_by_beta[beta]:
                key = (axis, alpha, physical_index, result_triple)
                part = coefficient * matrix_value
                residual[key] += part
                if beta == 0:
                    mutation_delta[key] += part
                contributions += 1
    residual = {key: z for key, z in residual.items() if z}
    mutation_delta = {key: z for key, z in mutation_delta.items() if z}
    assert len(residual) == 428800 and mutation_delta
    assert contributions == 1862784 and len(cache) == 135
    assert all(z.real == int(z.real) and z.imag == int(z.imag)
               for z in residual.values())
    radical_index = {triple: i for i, triple in enumerate(
        itertools.combinations(range(16), 3))}
    digest = hashlib.sha256()
    for (axis, alpha, physical_index, triple), z in sorted(residual.items()):
        digest.update(struct.pack("<6i", axis, alpha, physical_index,
                                  radical_index[triple], int(z.real), int(z.imag)))
    first_key, first_value = next(iter(sorted(residual.items())))
    physical_counts = Counter("44" if key[2] < 44 else "84"
                              for key in residual)
    report = {
        "schema": "coupled-vector-320-fk-degree2-36-radical-residual-v1",
        "passed": True,
        "source_abstract_scalar_terms": len(source["primitive_scalar_coefficients"]),
        "source_physical_radical_terms": len(physical_source),
        "external_operator_channels_cached": len(cache),
        "nonzero_action_contributions": contributions,
        "target_nonzero_cells": len(residual),
        "target_nonzero_by_physical_factor": dict(physical_counts),
        "first_nonzero_key": [first_key[0], first_key[1], first_key[2],
                              list(first_key[3])],
        "first_nonzero_value": [int(first_value.real), int(first_value.imag)],
        "full_sorted_record_sha256": digest.hexdigest(),
        "beta0_sign_mutation_changed_cells": len(mutation_delta),
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (SOURCE, FORM, CHARGE, Path(source_frame.__file__),
                          Path(bridge.__file__), Path(spinor.__file__),
                          Path(operator.__file__), Path(__file__))},
        "boundary": "The degree-two 36 scalar candidate has a nonzero radical degree-three 320 residual in the pinned FK active/radical charge split. This excludes the candidate as a standalone source at the special null fibre. A degree-three source correction may cancel it, so the result is not an obstruction to the coupled parent, a DVR no-go, or an irreducibility theorem. The full residual is reproducible from the script and bound by its sorted-record digest, not stored as a large payload.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "source_terms": len(physical_source),
                      "target_cells": len(residual),
                      "first": report["first_nonzero_value"]}))


if __name__ == "__main__":
    raise RuntimeError("Rejected: incorrect PBW frame and missing physical84 offset. Use v2.")
