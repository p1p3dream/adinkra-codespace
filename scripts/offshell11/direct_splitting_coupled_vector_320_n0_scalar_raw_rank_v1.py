#!/usr/bin/env python3
"""Exact rank-two raw 320 image of the two null degree-zero scalar sources."""

from __future__ import annotations

import hashlib
import itertools
import json
from pathlib import Path

import numpy as np

import direct_splitting_coupled_vector_320_gamma_trace_identity_v1 as operator
import vector_grade14_transverse_scalar_coordinate_charge_dual as split

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
ACTIVE = BASE / "coupled_vector_320_active_derivative_84_to_128_v1.json"
DERIVATIVE = BASE / "coupled_vector_320_physical_derivative_n0_join_v1.json"
CONTRACTION = BASE / "coupled_vector_320_n0_source_physical_contraction_v1.json"
OUT = BASE / "coupled_vector_320_n0_scalar_raw_rank_v1.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    assert not OUT.exists()
    active = json.loads(ACTIVE.read_text())
    derivative = json.loads(DERIVATIVE.read_text())
    contraction = json.loads(CONTRACTION.read_text())
    assert active["passed"] and derivative["passed"] and contraction["passed"]
    mapping = derivative["twice_physical_D_active_formal_mapping"]
    by_generator = {j: [(beta, value) for beta, (label, value) in enumerate(mapping)
                         if label == j + 16] for j in range(16)}
    assert all(len(entries) == 2 for entries in by_generator.values())
    unit_d = np.zeros((32, 84, 128), dtype=np.complex128)
    for generator, source, target, real, imag in active["entries"]:
        for beta, value in by_generator[generator]:
            unit_d[beta, source, target] += value * complex(real, imag)
    assert np.count_nonzero(unit_d) == 43008
    charge = split.charge_dual()
    d = np.stack([sign * unit_d[beta] for beta, sign in charge])
    _, c, gamma, metric, dual = operator.frame()
    triples = list(itertools.combinations(range(9), 3))
    images = []
    for null_axis in (0, 1):
        result = np.zeros((11, 32, 128), dtype=np.complex128)
        for physical, triple in enumerate(triples):
            ext = (null_axis, *(axis + 2 for axis in triple))
            _, raw = operator.jet.matrices(gamma, c, metric, ext)
            projected, _ = operator.jet.project(raw, dual, metric)
            result += np.einsum("aib,br->air", np.stack(projected),
                                d[:, physical, :], optimize=True)
        assert np.count_nonzero(result) > 0
        images.append(result.reshape(-1))
    first = next(i for i, value in enumerate(images[0]) if value)
    second = next(i for i in range(len(images[0]))
                  if images[0][first] * images[1][i] -
                  images[1][first] * images[0][i])
    values = [[images[j][i] for j in range(2)] for i in (first, second)]
    minor = values[0][0] * values[1][1] - values[0][1] * values[1][0]
    assert minor
    assert all(z.real == int(z.real) and z.imag == int(z.imag)
               for row in values for z in row)
    assert minor.real == int(minor.real) and minor.imag == int(minor.imag)
    report = {
        "schema": "coupled-vector-320-n0-scalar-raw-rank-v1",
        "passed": True,
        "orthonormal_null_source_axes": [0, 1],
        "transverse_diagonal_physical84_terms_per_source": 84,
        "raw_projected_320_image_shape_per_source": [11, 32, 128],
        "nonzero_cells_by_source": [int(np.count_nonzero(x)) for x in images],
        "rank_witness_flat_rows": [first, second],
        "rank_witness_matrix": [[[int(z.real), int(z.imag)] for z in row]
                                for row in values],
        "rank_witness_determinant": [int(minor.real), int(minor.imag)],
        "exact_raw_image_rank": 2,
        "normalization": "The common nonzero source -1/4 and derivative denominator 384 are suppressed. They do not change rank. The two orthonormal null axes span the same two-dimensional external Spin9-singlet space as the abstract null legs, up to an invertible light-cone frame change.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (ACTIVE, DERIVATIVE, CONTRACTION, split.GAMMA,
                          split.JOIN, Path(operator.__file__), Path(split.__file__),
                          Path(__file__))},
        "boundary": "Exact rank-two result for the two degree-zero scalar source images in the raw projected 320 tensor at the null special fiber. It does not establish a lift through the integral DVR constraint, an intrinsic scalar image valuation, incoming Q, null rotations, or irreducibility.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "nonzero": report["nonzero_cells_by_source"],
                      "minor": report["rank_witness_determinant"]}))


if __name__ == "__main__":
    main()
