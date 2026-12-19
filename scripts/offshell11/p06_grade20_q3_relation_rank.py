#!/usr/bin/env python3
"""Exact old-relation test for both grade20 q3 theta26 channels."""

from __future__ import annotations

import hashlib
import itertools
import json
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

from p06_grade20_q2_relation_rank import (
    ROOT, INVENTORY, INVENTORY_SHA, V, old_p_g_twice, raise_vector,
    vector_weight,
)
from p06_psi_q2_hom_inventory import VECTOR, add, decompose, sym_weights, tensor
from p06_curvature_fourform_grade26_hom_independent import fixture


OUT = ROOT / "docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade20-q3-relation-rank.json"
TARGET = (6, 2, 2, 0, 0)  # B5 20100


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def raise_tensor(column, root):
    sym, wedge = column
    result = defaultdict(int)
    for slot, vector in enumerate(sym):
        moved = raise_vector(vector, root)
        if moved is None:
            continue
        target = list(sym)
        target[slot] = moved[0]
        result[tuple(sorted(target)), wedge] += moved[1]
    for slot, vector in enumerate(wedge):
        moved = raise_vector(vector, root)
        if moved is None:
            continue
        target = list(wedge)
        target[slot] = moved[0]
        if len(set(target)) != 4:
            continue
        inversions = sum(target[a] > target[b]
                         for a in range(4) for b in range(a + 1, 4))
        result[sym, tuple(sorted(target))] += (
            moved[1] * (-1 if inversions & 1 else 1)
        )
    return {key: value for key, value in result.items() if value}


def nullspace(matrix, width):
    rows = [[Fraction(x) for x in row] for row in matrix]
    pivots = []
    rank = 0
    for col in range(width):
        pivot = next((i for i in range(rank, len(rows)) if rows[i][col]), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        factor = rows[rank][col]
        rows[rank] = [x / factor for x in rows[rank]]
        for i in range(len(rows)):
            if i != rank and rows[i][col]:
                factor = rows[i][col]
                rows[i] = [x - factor * y for x, y in zip(rows[i], rows[rank])]
        pivots.append(col)
        rank += 1
    basis = []
    for free in range(width):
        if free in pivots:
            continue
        vector = [Fraction(0)] * width
        vector[free] = 1
        for i, col in enumerate(pivots):
            vector[col] = -rows[i][free]
        basis.append(vector)
    return rank, basis


def main():
    assert sha(INVENTORY) == INVENTORY_SHA
    inventory = json.loads(INVENTORY.read_text())
    assert inventory["complete_Hom_inventory"]["20"][3]["channels"] == {
        "00100": 1, "20100": 1
    }
    fourform = Counter(add(*(VECTOR[i] for i in ids))
                       for ids in itertools.combinations(range(11), 4))
    domain = decompose(tensor(sym_weights(3), fourform))
    target_reps = fixture(26)
    assert {label: domain[label] for label in ("00100", "20100")} == {
        "00100": 1, "20100": 1
    }
    assert {label: target_reps[label] for label in ("00100", "20100")} == {
        "00100": 1, "20100": 1
    }
    relation = (0, 1, 2, 10)  # p wedge v2 wedge v3 wedge n
    assert old_p_g_twice(sum(1 << i for i in relation)) == {}
    columns = [
        (sym, wedge)
        for sym in itertools.combinations_with_replacement(range(11), 3)
        for wedge in itertools.combinations(range(11), 4)
        if tuple(sum(vector_weight(v)[k] for v in sym + wedge)
                 for k in range(5)) == TARGET
    ]
    assert len(columns) == 14
    relation_column = ((0, 0, 0), relation)
    assert columns[0] == relation_column
    per_root = []
    matrix = []
    for root in range(5):
        images = [raise_tensor(column, root) for column in columns]
        keys = sorted(set().union(*(set(image) for image in images)))
        rows = [[image.get(key, 0) for image in images] for key in keys]
        per_root.append(len(rows))
        matrix.extend(rows)
    rank, basis = nullspace(matrix, len(columns))
    assert rank == 13 and len(basis) == 1
    highest = basis[0]
    assert highest[0] == 1
    assert all(x.denominator in (1, 2) for x in highest)
    # This mixed pointwise-null relation does not lift to regular
    # ker P_G=ker i_p. It is a diagnostic, not a descent obstruction.
    # The regular kernel at a nonnull frame is Spin10 Lambda4(10)=210.
    # B5 20100 has orthogonal highest lambda=(3,1,1,0,0), while
    # Spin10 210 has mu=(1,1,1,1,0). The fourth interlacing
    # inequality lambda4>=mu4 fails (0<1), so 20100 contains no 210.
    # Equivariance kills the entire regular kernel on the nonnull
    # locus; polynomial density extends this identity globally.
    lambda_b5 = (3, 1, 1, 0, 0)
    mu_210 = (1, 1, 1, 1, 0)
    assert lambda_b5[3] < mu_210[3]
    receipt = {
        "schema": "p06-grade20-q3-old-relation-rank-v1",
        "passed": True,
        "q3_channels": {"00100": 1, "20100": 1},
        "domain_irrep_multiplicities": {"00100": 1, "20100": 1},
        "target_theta26_irrep_multiplicities": {"00100": 1, "20100": 1},
        "20100_doubled_highest_weight": TARGET,
        "20100_weight_columns": [[list(sym), list(wedge)] for sym, wedge in columns],
        "raising_rows_by_root": per_root,
        "raising_rank": rank,
        "highest_nullity": len(basis),
        "highest_vector": [str(x) for x in highest],
        "20100_pointwise_diagnostic": "A=p wedge n wedge v2 wedge v3 is in the extra 36-dimensional pointwise null ker P_G but not in the specialization of regular ker i_p. Its nonzero highest projection is retained only as a rejected descent diagnostic.",
        "20100_regular_kernel_valid_for_pointwise_sample": False,
        "20100_regular_relation_result": "The regular nonnull kernel is Spin10 transverse Lambda4=210. B5 20100 branches without 210 because interlacing lambda4=0<mu4=1. Hence its equivariant source map annihilates the regular kernel and descends through intrinsic P_G by polynomial density.",
        "20100_schur_step": "Source and theta26 target each contain one 20100, so their nonzero equivariant embedding remains a genuine new intrinsic G4 channel.",
        "00100_result": "p² i_p A = i_p P_G A by i_p²=0; source-level relation-compatible, already a P_G composition",
        "effective_q3_source_level_descending_dimension": 2,
        "scope": "Complete q3 theta26 regular-kernel descent test. The mixed pointwise-null sample is not an intrinsic relation. C_sigma and image-only relation descent remain separate.",
        "input_sha256": {str(INVENTORY.relative_to(ROOT)): INVENTORY_SHA},
    }
    OUT.write_text(json.dumps(receipt, indent=2) + "\n")
    print(OUT)
    print(sha(OUT))


if __name__ == "__main__":
    main()
