#!/usr/bin/env python3
"""Exact five Spin9 spinor highest lines in external source times physical 128."""

from __future__ import annotations

import hashlib
import itertools
import json
from collections import defaultdict
from pathlib import Path

import p06_grade24_h3_type768_highest_gate as spin
from p06_selector_n1_128_right128_total768_highest import exact_kernel, add
import direct_splitting_coupled_vector_320_morita_source_scalar_n0_v1 as source0

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
GAMMA = BASE / "coupled_vector_320_abstract_spin9_gamma_v1.json"
FACTORS = BASE / "coupled_vector_320_morita_factorized_scalar_v1.json"
OUT = BASE / "coupled_vector_320_source_spinor_factor_highest_v1.json"
HIGHEST = spin.sw(0)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    assert not OUT.exists()
    gamma_receipt = json.loads(GAMMA.read_text())
    factors = json.loads(FACTORS.read_text())
    assert gamma_receipt["passed"] and factors["passed"]
    gamma = [[[0 for _ in range(16)] for _ in range(16)] for _ in range(9)]
    for v, a, b, value in gamma_receipt["nonzero_gamma_entries"]:
        gamma[v][b][a] = value
    externals = [("form", axes) for axes in itertools.combinations(range(11), 4)]
    externals += [("vector", (axis,)) for axis in range(11)]
    columns = [(kind, axes, v, a) for kind, axes in externals
               for v in range(9) for a in range(16)
               if tuple(source0.weight(axes)[i] + spin.vw(v)[i] + spin.sw(a)[i]
                        for i in range(4)) == HIGHEST]
    assert len(columns) == 684
    rows = defaultdict(dict)
    for column, (kind, axes, v, a) in enumerate(columns):
        for root in range(4):
            for moved, coefficient in source0.external_roots(kind, axes, root):
                add(rows, ("raising", root, kind, moved, v, a), column, coefficient)
            moved_v = spin.vector_raise(v, root)
            if moved_v:
                add(rows, ("raising", root, kind, axes, moved_v[0], a),
                    column, moved_v[1])
            moved_a = spin.spin_raise(a, root)
            if moved_a is not None:
                add(rows, ("raising", root, kind, axes, v, moved_a), column, 1)
        for output in range(16):
            add(rows, ("physical_gamma_trace", kind, axes, output), column,
                gamma[v][output][a])
    rank, basis = exact_kernel(rows, len(columns))
    assert rank == 679 and len(basis) == 5
    assert all(all(sum(value * vector[j] for j, value in row.items()) == 0
                   for row in rows.values()) for vector in basis)
    supports = [[[kind, list(axes), v, a, value]
                 for (kind, axes, v, a), value in zip(columns, vector) if value]
                for vector in basis]
    report = {
        "schema": "coupled-vector-320-source-spinor-factor-highest-v1",
        "passed": True,
        "highest_weight_doubled": list(HIGHEST),
        "ambient_weight_columns": len(columns),
        "raising_and_gamma_trace_rows": len(rows),
        "exact_rank": rank,
        "highest_line_count": len(basis),
        "support_counts": [len(support) for support in supports],
        "basis": supports,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (GAMMA, FACTORS, Path(spin.__file__),
                          Path(source0.__file__),
                          Path(exact_kernel.__code__.co_filename).resolve(),
                          Path(__file__))},
        "boundary": "Exact abstract five-dimensional Spin9 spinor highest space in the source external-times-physical factor. Pairing to the radical spinor at degree one, physical frame joins, operator entries and DVR valuations are not supplied.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "columns": len(columns), "rows": len(rows), "rank": rank,
                      "supports": report["support_counts"]}))


if __name__ == "__main__":
    main()
