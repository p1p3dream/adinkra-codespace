#!/usr/bin/env python3
"""Primitive constrained gauge image at the generic-null DVR point."""
from __future__ import annotations

import hashlib
import itertools
import json
from pathlib import Path

import numpy as np

from verify_p04_first_slice_rank import rref
from p04_hook_stf54_275_compensator import rank_p, tracefree65_basis
from p04_aux65_composition_screen import ETA

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
OUT = BASE / "hook_stf54_275_dvr_rank.json"


def determinant_integer(matrix):
    a = [[int(x) for x in row] for row in matrix]
    n = len(a)
    sign, previous = 1, 1
    for k in range(n - 1):
        if a[k][k] == 0:
            j = next(j for j in range(k + 1, n) if a[j][k])
            a[k], a[j] = a[j], a[k]
            sign = -sign
        pivot = a[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                numerator = a[i][j] * pivot - a[i][k] * a[k][j]
                assert numerator % previous == 0
                a[i][j] = numerator // previous
        for i in range(k + 1, n):
            a[i][k] = 0
        previous = pivot
    return sign * a[-1][-1]


def main():
    basis = tracefree65_basis()
    p = np.array([1, 1] + [0] * 9, dtype=np.int64)
    pcov = np.array([ETA[i] * p[i] for i in range(11)], dtype=np.int64)
    contraction = np.asarray([p @ h for h in basis], dtype=np.int64).T
    reduced, pivots = rref(contraction.tolist(), 65)
    assert len(pivots) == 11
    assert all(x.denominator == 1 for row in reduced for x in row)
    minor = contraction[:, pivots]
    determinant = determinant_integer(minor)
    assert abs(determinant) == 1
    free = [j for j in range(65) if j not in pivots]
    assert len(free) == 54
    h_sources = []
    for j in free:
        h = basis[j].copy()
        for row, pivot in enumerate(pivots):
            h -= int(reduced[row][j]) * basis[pivot]
        assert not np.any(p @ h)
        assert sum(ETA[i] * h[i, i] for i in range(11)) == 0
        h_sources.append(h)
    triples = list(itertools.combinations_with_replacement(range(11), 3))
    assert len(triples) == 286
    image = np.zeros((286, 54), dtype=np.int64)
    for col, h in enumerate(h_sources):
        for row, (a, b, c) in enumerate(triples):
            image[row, col] = pcov[a] * h[b, c] + pcov[b] * h[a, c] + pcov[c] * h[a, b]
        # Trace of p_cov symmetric-product h is 2 p^a h_ab=0.
        for c in range(11):
            trace = sum(ETA[a] * (pcov[a] * h[a, c] + pcov[a] * h[a, c]
                                   + pcov[c] * h[a, a]) for a in range(11))
            assert trace == 0
    ranks = {str(prime): rank_p(image, prime) for prime in (65521, 65519)}
    assert set(ranks.values()) == {54}
    result = {
        "passed": True,
        "null_momentum": [int(x) for x in p],
        "null_p_squared": sum(ETA[i] * int(p[i]) ** 2 for i in range(11)),
        "parameter_presentation": "P=ker[C(p):Sym2_0 V tensor Q[p] -> V tensor Q[p]], C(p)h=p^a h_ab",
        "constraint_pivot_columns_at_null": pivots,
        "constraint_pivot_minor_determinant_at_null": determinant,
        "local_DVR_parameter_basis_rank": len(free),
        "new_275_graph_component_mod_s_ranks": ranks,
        "new_275_component_nonzero_cells": int(np.count_nonzero(image)),
        "new_275_component_max_abs": int(np.max(np.abs(image))),
        "image_matrix_sha256": hashlib.sha256(image.astype("<i8").tobytes()).hexdigest(),
        "nakayama_conclusion": "At this null DVR point a 54x54 minor of the 275 component is a unit modulo s. The new graph image is primitive/direct-summand locally and does not disappear pointwise or acquire new s-torsion by itself.",
        "scope": "Local chart with p0=1 near the fixed null point; does not establish global polynomial generators/syzygies for P or saturation of the preexisting K_A image. New fermion/auxiliary Q blocks remain open.",
        "source_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    }
    assert result["null_p_squared"] == 0
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print({k: result[k] for k in ("constraint_pivot_minor_determinant_at_null", "local_DVR_parameter_basis_rank", "new_275_graph_component_mod_s_ranks")})


if __name__ == "__main__":
    main()
