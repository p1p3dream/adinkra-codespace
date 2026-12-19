#!/usr/bin/env python3
"""Exact N_old rank on the two Spin9 type768 h=3 N2 correction sources."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import vector_grade14_odd16_n2_probe as raw
import vector_grade14_strict_source_m_row_exact as qscreen
import vector_grade14_strict_source_n_row_exact as nscreen
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd


ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-physical-source.json"
SOURCE_SHA = "b3b1485a13611e9b6be7a6929830790f1504ca499598d6221afa365d78a82664"
OUT = ROOT / "docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-nold-rank.json"
ROWS = ((15, 1196), (63, 764))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def fock_source(records, dual_column, inverse):
    result = {}
    for physical, a, b, re, im in records:
        for radical, factor in raw.radial_w2(a, b, dual_column).items():
            for active, coefficient in inverse[128 + physical].items():
                key = (active << 8) | radical
                value = raw.zmul((re, im), coefficient)
                old = result.get(key, (0, 0))
                result[key] = old[0] + factor * value[0], old[1] + factor * value[1]
    return {key: value for key, value in result.items() if value != (0, 0)}


def nold_residual(source, b8_terms, charge):
    projected = qscreen.project(source, 3)
    b8 = nscreen.b8_apply_int(projected, b8_terms, charge) if projected else {}
    residual = nscreen.subtract_scaled(b8, projected, 15360)
    return projected, residual


def main():
    assert sha(SOURCE) == SOURCE_SHA
    assert sha(cd.GAMMA) == cd.GAMMA_SHA
    assert sha(cd.JOIN) == cd.JOIN_SHA
    assert sha(cd.WEYL / "receipt.json") == cd.WEYL_SHA
    source = json.loads(SOURCE.read_text())["sources"]
    _, inverse = cd.read_join()
    terms = nscreen.b8_integer_terms()
    charge = cd.charge_dual()
    residuals = {}
    statistics = {}
    for dual_column, _ in ROWS:
        for seed_index, seed in enumerate(source):
            fock = fock_source(seed["records"], dual_column, inverse)
            projected, residual = nold_residual(fock, terms, charge)
            residuals[dual_column, seed_index] = residual
            statistics[f"c{dual_column}_seed{seed_index}"] = {
                "fock_source_support": len(fock),
                "q3_support": len(projected),
                "N_old_residual_support": len(residual),
            }
    matrix = [
        [residuals[column, seed].get(key, (0, 0)) for seed in range(2)]
        for column, key in ROWS
    ]
    expected = [
        [(0, 0), (0, 752198925586268160000)],
        [(0, 200586380156338176000), (0, 451319355351760896000)],
    ]
    assert matrix == expected, matrix
    determinant = raw.zadd(
        raw.zmul(matrix[0][0], matrix[1][1]),
        tuple(-x for x in raw.zmul(matrix[0][1], matrix[1][0])),
    )
    assert determinant == (150880859640836315938977694781276160000000, 0)
    assert statistics == {
        "c15_seed0": {"fock_source_support": 4, "q3_support": 24, "N_old_residual_support": 0},
        "c15_seed1": {"fock_source_support": 5, "q3_support": 16, "N_old_residual_support": 32},
        "c63_seed0": {"fock_source_support": 6, "q3_support": 112, "N_old_residual_support": 177},
        "c63_seed1": {"fock_source_support": 7, "q3_support": 64, "N_old_residual_support": 177},
    }
    payload = {
        "schema": "p06-grade24-h3-type768-nold-rank-v1",
        "passed": True,
        "typed_source_sha256": SOURCE_SHA,
        "q3_projector": "product over m=0..8 except m=3 of ((2q)^2-4m^2)",
        "N_old_residual": "(B8_Weyl_integer_numerator-15360) P_q3",
        "B8_terms": len(terms),
        "dual_column_and_output_key_rows": ROWS,
        "matrix_gaussian_integers": [[list(value) for value in row] for row in matrix],
        "determinant_gaussian_integer": list(determinant),
        "statistics": statistics,
        "inference": "The two abstract highest seeds span every Spin9 type768 in physical128 tensor Lambda2(S16). The common N_old constraint is injective on this two-copy source; hence either C_sigma has no type768 N2 correction at h=3.",
        "scope": "Source constraint only. No F(1) target type768 projection or selector obstruction is claimed.",
    }
    OUT.write_text(json.dumps(payload, indent=2) + "\n")
    print(OUT)
    print(sha(OUT))


if __name__ == "__main__":
    main()
