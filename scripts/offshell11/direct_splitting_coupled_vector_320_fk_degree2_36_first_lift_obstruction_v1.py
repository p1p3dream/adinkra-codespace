#!/usr/bin/env python3
"""Exact degree-three obstruction for the pinned degree-two 36 candidate."""

from __future__ import annotations

import hashlib
import json
from collections import defaultdict

import numpy as np

import direct_splitting_coupled_vector_320_fk_degree2_36_radical_residual_v2 as residual_job
import p06_grade24_h3_type768_highest_gate as spinor


ROOT = residual_job.ROOT
BASE = residual_job.BASE
HIGHEST = BASE / "coupled_vector_320_radical_highest_k3_v1.json"
TARGET = BASE / "coupled_vector_320_odd_factor_degree3_physical_v1.json"
FACTOR = BASE / "coupled_vector_320_fk_degree3_factor_block_v1.json"
OUT = BASE / "coupled_vector_320_fk_degree2_36_first_lift_obstruction_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    residual = residual_job.main()
    highest = json.loads(HIGHEST.read_text())["irreps"]
    target = json.loads(TARGET.read_text())["target"]
    factors = json.loads(FACTOR.read_text())["blocks"]
    phase, _ = spinor.phase_adapter(spinor.read_gamma())
    expected = [
        {
            "weight": [3, 1, 1, 1],
            "coordinates": [-48, 0, 1776, 0, 0, 0, 0, 0, 960, 0, 0, 0, 0, 0],
            "left_annihilator": [1831, 0, -77, 0, -231, 0, 0, 0, 223, 0, 0, 0, 0, 0],
            "pairing": -10560,
            "support": 546,
        },
        {
            "weight": [3, 3, 1, 1],
            "coordinates": [0, 0, 68, 0, 348, 0, 0, -48, 0, 0],
            "left_annihilator": [-174, 0, 537, 0, 197, 0, 0, 0, 0, 0],
            "pairing": 105072,
            "support": 308,
        },
    ]
    checks = []
    for h, t, factor, e in zip(highest, target, factors, expected):
        assert h["highest_weight"] == t["weight_doubled"] == factor["weight_doubled"] == e["weight"]
        ell = defaultdict(int)
        for abstract_triple, value in h["basis_support"]:
            formal = tuple(abstract_triple)
            partner = tuple(sorted(15 - a for a in formal))
            # The radical metric is anti-diagonal. Exterior degree three
            # contributes a minus from the reversal permutation.
            ell[partner] += int(-value * np.prod([phase[a] for a in formal])
                                * np.prod([phase[a] for a in abstract_triple]))
        contracted = defaultdict(complex)
        for (axis, alpha, physical, triple), value in residual.items():
            if triple in ell:
                contracted[(axis, alpha, physical)] += ell[triple] * value
        contracted = {k: v for k, v in contracted.items() if v}
        assert len(contracted) == e["support"]
        rows = 11 * 32 * 128
        basis = np.zeros((rows, len(t["lines"])), dtype=np.complex128)
        result = np.zeros(rows, dtype=np.complex128)
        for column, line in enumerate(t["lines"]):
            for axis, alpha, physical, real, imag in line["records"]:
                basis[(axis * 32 + alpha) * 128 + physical, column] += complex(real, imag)
        for (axis, alpha, physical), value in contracted.items():
            result[(axis * 32 + alpha) * 128 + physical] = value
        coordinates = np.array(e["coordinates"], dtype=np.complex128)
        assert np.array_equal(basis @ coordinates, result)
        matrix = np.array([[imag for real, imag in row]
                           for row in factor["coefficient_numerators"]],
                          dtype=np.int64)
        assert np.count_nonzero([[real for real, imag in row]
                                 for row in factor["coefficient_numerators"]]) == 0
        functional = np.array(e["left_annihilator"], dtype=np.int64)
        assert np.array_equal(functional @ matrix,
                              np.zeros(matrix.shape[1], dtype=np.int64))
        pairing = int(functional @ coordinates.real.astype(np.int64))
        assert pairing == e["pairing"] != 0
        checks.append({
            "weight_doubled": e["weight"],
            "contracted_target_nonzero_cells": len(contracted),
            "full_tensor_target_residual_nonzero_cells": 0,
            "target_highest_coordinates": e["coordinates"],
            "active_factor_matrix_rank": factor["exact_coefficient_rank"],
            "left_annihilator": e["left_annihilator"],
            "left_annihilator_times_active_factor_nonzero_cells": 0,
            "left_annihilator_times_radical_residual": pairing,
        })
    report = {
        "schema": "coupled-vector-320-fk-degree2-36-first-lift-obstruction-v1",
        "passed": True,
        "channels": checks,
        "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in
                         (HIGHEST, TARGET, FACTOR, residual_job.OUT,
                          residual_job.CHARGE, residual_job.SOURCE,
                          residual_job.FORM, __import__("pathlib").Path(__file__))},
        "boundary": "The pinned degree-two Spin9-36 special-fibre scalar cannot be corrected by any degree-three source term under the fixed coupled 320 map, because both radical-degree-three highest projections are outside the corresponding active-factor images. This excludes this particular candidate's first lift only. It does not exclude other low-degree candidates, all DVR sections, the parent class, or irreducibility.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "nonzero_pairings": [c["left_annihilator_times_radical_residual"]
                                           for c in checks]}))


if __name__ == "__main__":
    main()
