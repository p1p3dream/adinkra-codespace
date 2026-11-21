#!/usr/bin/env python3
"""Exact factor-level first-lift test for the degree-zero null-leg line."""

from __future__ import annotations

import hashlib
import itertools
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

import direct_splitting_coupled_vector_320_gamma_trace_identity_v1 as operator
import direct_splitting_coupled_vector_320_source_spinor_factor_physical_v1 as source_frame
import direct_splitting_coupled_vector_320_transverse_form_frame_join_v1 as bridge
import p06_grade24_h3_type768_highest_gate as spinor


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
SOURCE = BASE / "coupled_vector_320_morita_source_scalar_n0_v1.json"
FORM = BASE / "coupled_vector_320_transverse_form_frame_join_v1.json"
TARGET = BASE / "coupled_vector_320_target_projected_spinor_frame_v1.json"
FACTOR = BASE / "coupled_vector_320_fk_n1_highest_block_v2.json"
CHARGE = BASE / "coupled_vector_320_fk_radical_charge_split_v1.json"
OUT = BASE / "coupled_vector_320_fk_n0_first_lift_factor_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    source = json.loads(SOURCE.read_text())
    form = json.loads(FORM.read_text())
    target = json.loads(TARGET.read_text())
    factor = json.loads(FACTOR.read_text())
    charge = json.loads(CHARGE.read_text())
    assert all(x["passed"] for x in (source, form, target, factor, charge))
    line = source["basis"][1]
    assert all(record[1][-1] == 10 and record[2] == "84" for record in line)
    n = np.array([[complex(*z) for z in row]
                  for row in form["vector_inverse_numerator"]])
    wedge = bridge.wedge3(n)
    triples = list(itertools.combinations(range(9), 3))
    triple_index = {t: i for i, t in enumerate(triples)}
    physical_source = defaultdict(complex)
    for kind, axes, _, physical_axes, value in line:
        external = source_frame.exterior_numerators(kind, tuple(axes))
        for orth_axes, external_value in external.items():
            for physical, physical_value in enumerate(
                    wedge[triple_index[tuple(physical_axes)]]):
                if physical_value:
                    physical_source[(kind, orth_axes, 44 + physical)] += (
                        value * external_value * physical_value)
    physical_source = {k: z for k, z in physical_source.items() if z}
    assert len(physical_source) == 168
    phase, _ = spinor.phase_adapter(spinor.read_gamma())
    assert phase[0] == 1
    _, c, gamma, metric, dual = operator.frame()
    cache = {}
    contracted = defaultdict(complex)
    for (kind, axes, physical), value in physical_source.items():
        if (kind, axes) not in cache:
            if kind == "form":
                _, raw = operator.jet.matrices(gamma, c, metric, axes)
            else:
                raw = [np.zeros((32, 32), dtype=np.complex128)
                       for _ in range(11)]
                raw[axes[0]] = c.astype(np.complex128)
            cache[(kind, axes)], _ = operator.jet.project(raw, dual, metric)
        # The radical highest vector is e_0. The invariant B1 pairing
        # picks formal radical label 15, hence beta=0 in the charge split.
        for axis, matrix in enumerate(cache[(kind, axes)]):
            for alpha in range(32):
                z = matrix[alpha, 0]
                if z:
                    contracted[(axis, alpha, physical)] += -phase[0] * value * z
    contracted = {k: z for k, z in contracted.items() if z}
    assert len(contracted) == 924
    rows = 11 * 32 * 128
    target_matrix = np.zeros((rows, 8), dtype=np.complex128)
    result = np.zeros(rows, dtype=np.complex128)
    for column, target_line in enumerate(target["lines"]):
        for axis, alpha, physical, real, imag in target_line["records"]:
            target_matrix[(axis * 32 + alpha) * 128 + physical, column] += complex(real, imag)
    for (axis, alpha, physical), value in contracted.items():
        result[(axis * 32 + alpha) * 128 + physical] = value
    coordinates = np.array([0, 0, -24, 0, 0, 0, 4, 0], dtype=np.complex128)
    assert np.array_equal(target_matrix @ coordinates, result)
    active_imag = np.array([[imag for real, imag in row]
                            for row in factor["coefficient_numerators"]],
                           dtype=np.int64)
    assert all(real == 0 for row in factor["coefficient_numerators"]
               for real, _ in row)
    numerator = np.array([-1, 0, 0, -1, 21], dtype=np.int64)
    assert np.array_equal(active_imag @ numerator,
                          2304 * coordinates.real.astype(np.int64))
    report = {
        "schema": "coupled-vector-320-fk-n0-first-lift-factor-v1",
        "passed": True,
        "source_null_leg": 10,
        "source_physical_nonzero_terms": len(physical_source),
        "radical_degree1_highest_projection_nonzero_cells": len(contracted),
        "full_tensor_target_basis_residual_nonzero_cells": 0,
        "target_highest_coordinates": [int(x) for x in coordinates.real],
        "active_factor_matrix_shape": [8, 5],
        "active_factor_image_solution_numerator": numerator.tolist(),
        "active_factor_image_solution_denominator": 2304,
        "active_factor_image_relation": "A_imag * numerator = 2304 * target_highest_coordinates",
        "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in
                         (SOURCE, FORM, TARGET, FACTOR, CHARGE,
                          Path(source_frame.__file__), Path(operator.__file__),
                          Path(__file__))},
        "boundary": "The degree-zero null-leg candidate's radical-degree-one highest projection lies in the degree-one active-factor image. This clears this necessary factor-level first-lift gate; it does not construct or certify a complete invariant scalar correction, an integral DVR lift, or a physical head.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "target_cells": len(contracted),
                      "solution_numerator": numerator.tolist()}))


if __name__ == "__main__":
    main()
