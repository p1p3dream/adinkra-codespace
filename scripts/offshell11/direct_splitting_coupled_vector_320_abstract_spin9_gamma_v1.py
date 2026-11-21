#!/usr/bin/env python3
"""Construct the unique abstract Spin9 gamma trace from root covariance."""

from __future__ import annotations

import hashlib
import json
from collections import defaultdict
from pathlib import Path

import p06_grade24_h3_type768_highest_gate as spin
from p06_selector_n1_128_right128_total768_highest import exact_kernel, add

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
OUT = BASE / "coupled_vector_320_abstract_spin9_gamma_v1.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    assert not OUT.exists()
    columns = []
    for v in range(9):
        for a in range(16):
            weight = tuple(spin.vw(v)[i] + spin.sw(a)[i] for i in range(4))
            b = spin.SPIN_LOOKUP.get(weight)
            if b is not None:
                columns.append((v, a, b))
    assert len(columns) == 80
    lookup = {key: j for j, key in enumerate(columns)}
    rows = defaultdict(dict)
    for v in range(9):
        for a in range(16):
            for root in range(4):
                moved_v = spin.vector_raise(v, root)
                moved_a = spin.spin_raise(a, root)
                for output in range(16):
                    key = ("root", root, v, a, output)
                    if moved_v is not None:
                        j = lookup.get((moved_v[0], a, output))
                        if j is not None:
                            add(rows, key, j, moved_v[1])
                    if moved_a is not None:
                        j = lookup.get((v, moved_a, output))
                        if j is not None:
                            add(rows, key, j, 1)
                    for b in range(16):
                        j = lookup.get((v, a, b))
                        if j is not None and spin.spin_raise(b, root) == output:
                            add(rows, key, j, -1)
    rank, basis = exact_kernel(rows, len(columns))
    assert len(basis) == 1 and rank == 79
    vector = basis[0]
    assert all(sum(value * vector[j] for j, value in row.items()) == 0
               for row in rows.values())
    gamma = [[[0 for _ in range(16)] for _ in range(16)] for _ in range(9)]
    for (v, a, b), coefficient in zip(columns, vector):
        gamma[v][b][a] = coefficient
    products = {}
    for v in range(9):
        for w in range(9):
            matrix = [[sum(gamma[v][i][k] * gamma[w][k][j] +
                           gamma[w][i][k] * gamma[v][k][j]
                           for k in range(16)) for j in range(16)]
                      for i in range(16)]
            nonzero = [(i, j, matrix[i][j]) for i in range(16) for j in range(16)
                       if matrix[i][j]]
            expected = ([(i, i, 2) for i in range(16)] if v == w == 4 else
                        [(i, i, 1) for i in range(16)] if v != w and v + w == 8 else [])
            assert nonzero == expected
            products[f"{v},{w}"] = nonzero
    mutant = [[row.copy() for row in axis] for axis in gamma]
    mutant[4][0][0] += 1
    assert any(sum(mutant[4][i][k] * mutant[4][k][j]
                   for k in range(16)) != (1 if i == j else 0)
               for i in range(16) for j in range(16))
    report = {
        "schema": "coupled-vector-320-abstract-spin9-gamma-v1",
        "passed": True,
        "weight_compatible_columns": len(columns),
        "raising_covariance_rows": len(rows),
        "exact_rank": rank,
        "nonzero_gamma_entries": [[v, a, b, value]
                                  for (v, a, b), value in zip(columns, vector) if value],
        "clifford_anticommutator_nonzero_cells": products,
        "wrong_gamma_entry_mutation_detected": True,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (Path(spin.__file__),
                                      Path(exact_kernel.__code__.co_filename).resolve(),
                                      Path(__file__))},
        "boundary": "Abstract root-covariant 9x16 gamma trace only. Physical charge-dual convention and coupled W320 tensor variance remain to be bound.",
    }
    OUT.write_text(json.dumps(report, sort_keys=True, indent=2) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "columns": len(columns), "rank": rank,
                      "gamma_nonzeros": len(report["nonzero_gamma_entries"]) }))


if __name__ == "__main__":
    main()
