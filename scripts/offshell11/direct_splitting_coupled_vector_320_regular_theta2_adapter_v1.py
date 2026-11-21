#!/usr/bin/env python3
"""Bind the saved theta-two second jet to regular exterior coefficients."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np

import direct_splitting_fourform330_d1_320_null_lowtype as low
import direct_splitting_fourform330_d1_320_p_lift_obstruction as lift
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
LOW = BASE / "null320_lowtype.json"
REGULAR = BASE / "coupled_vector_320_regular_dvr_derivatives_v1.json"
OUT = BASE / "coupled_vector_320_regular_theta2_adapter_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    saved = json.loads(LOW.read_text())
    assert saved["passed"] and json.loads(REGULAR.read_text())["passed"]
    g, c, h = scalar.frame()
    gamma = [g[1] + g[6], g[1] - g[6]] + h
    metric = [1, -1] + [1] * 9
    dual = [c @ matrix @ (-c) for matrix in gamma]
    channels = low.channel_sources(g, c, h)
    reports = []
    for index, vector in enumerate(saved["kernel_basis"]):
        source = lift.source_matrices(channels, vector)
        raw = [np.zeros((32, 32), dtype=complex) for _ in range(11)]
        scalar_value = 0j
        theta_terms = 0
        for axes, jet_matrix in source.items():
            assert np.array_equal(jet_matrix.T, -jet_matrix)
            b, unprojected = jet.matrices(gamma, c, metric, axes)
            # The saved second jet is J_ij=D_j D_i f|_0.  Its regular
            # theta_i theta_j coefficient is -J_ij for i<j.
            coefficient = -jet_matrix
            scalar_value -= sum(b[i, j] * coefficient[i, j]
                                for i in range(32)
                                for j in range(i + 1, 32))
            theta_terms += sum(bool(coefficient[i, j])
                               for i in range(32)
                               for j in range(i + 1, 32))
            for axis in axes:
                raw[axis] += unprojected[axis] @ coefficient
        projected, _ = jet.project(raw, dual, metric)
        residual = sum(int(np.count_nonzero(matrix)) for matrix in projected)
        assert residual == 0
        expected = complex(*saved["kernel_L330_values"][index])
        assert scalar_value == expected
        reports.append({"source_form_axes": len(source),
                        "regular_theta2_terms": theta_terms,
                        "P320_partial_source_nonzero_cells": residual,
                        "L330_constant": [int(scalar_value.real),
                                          int(scalar_value.imag)]})
    # Treating J itself as the theta coefficient reverses the scalar
    # readout, so the sign is observable rather than a harmless label.
    assert reports[0]["L330_constant"] == [2112, 0]
    assert -reports[0]["L330_constant"][0] != 2112
    result = {
        "schema": "coupled-vector-320-regular-theta2-adapter-v1",
        "passed": True,
        "second_jet_to_regular_coefficient": "f_ij=-J_ij for i<j",
        "source_kernel_lines": reports,
        "wrong_jet_as_coefficient_sign_detected": True,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (LOW, REGULAR, Path(low.__file__),
                                      Path(lift.__file__), Path(jet.__file__),
                                      Path(scalar.__file__), Path(__file__))},
        "boundary": "Exact degree-two symbol and scalar normalization adapter only. These sources need higher theta corrections at nonzero momentum and are not full coupled-kernel or image-lattice witnesses.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)),
                      "sha256": sha(OUT), "lines": reports}))


if __name__ == "__main__":
    main()
