#!/usr/bin/env python3
"""Exact eight Spin9 spinor-highest lines in 320 times physical 44+84."""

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
NULL = BASE / "coupled_vector_320_external_null_spinor_split_v1.json"
FACTORS = BASE / "coupled_vector_320_morita_factorized_scalar_v1.json"
OUT = BASE / "coupled_vector_320_target_spinor_factor_highest_v1.json"
HIGHEST = spin.sw(0)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def trace44(axes: tuple[int, ...]) -> int:
    return 2 if axes == (4, 4) else 1 if sum(axes) == 8 else 0


def main() -> None:
    assert not OUT.exists()
    gamma_receipt = json.loads(GAMMA.read_text())
    null = json.loads(NULL.read_text())
    factors = json.loads(FACTORS.read_text())
    assert gamma_receipt["passed"] and null["passed"] and factors["passed"]
    gamma = [[[0 for _ in range(16)] for _ in range(16)] for _ in range(9)]
    for v, a, b, value in gamma_receipt["nonzero_gamma_entries"]:
        gamma[v][b][a] = value
    physicals = [("44", axes) for axes in
                 itertools.combinations_with_replacement(range(9), 2)]
    physicals += [("84", axes) for axes in itertools.combinations(range(9), 3)]
    columns = [(v, copy, a, kind, axes) for v in range(11)
               for copy in range(2) for a in range(16)
               for kind, axes in physicals
               if tuple((spin.vw(v)[i] if v < 9 else 0) + spin.sw(a)[i] +
                        source0.weight(axes)[i] for i in range(4)) == HIGHEST]
    assert len(columns) == 686
    rows = defaultdict(dict)
    for column, (v, copy, a, kind, axes) in enumerate(columns):
        for root in range(4):
            if v < 9:
                moved = spin.vector_raise(v, root)
                if moved:
                    add(rows, ("raising", root, moved[0], copy, a, kind, axes),
                        column, moved[1])
            moved_a = spin.spin_raise(a, root)
            if moved_a is not None:
                add(rows, ("raising", root, v, copy, moved_a, kind, axes),
                    column, 1)
            for moved_axes, coefficient in source0.physical_roots(kind, axes, root):
                add(rows, ("raising", root, v, copy, a, kind, moved_axes),
                    column, coefficient)
        if v < 9:
            for output in range(16):
                add(rows, ("external_gamma_trace", copy, output, kind, axes),
                    column, (1 if copy == 0 else -1) * gamma[v][output][a])
        elif (v == 9 and copy == 1) or (v == 10 and copy == 0):
            add(rows, ("external_gamma_trace", 1 - copy, a, kind, axes),
                column, 1)
        if kind == "44":
            add(rows, ("physical44_trace", v, copy, a), column, trace44(axes))
    rank, basis = exact_kernel(rows, len(columns))
    assert rank == 678 and len(basis) == 8
    assert all(all(sum(value * vector[j] for j, value in row.items()) == 0
                   for row in rows.values()) for vector in basis)
    supports = [[[v, copy, a, kind, list(axes), value]
                 for (v, copy, a, kind, axes), value in zip(columns, vector) if value]
                for vector in basis]
    report = {
        "schema": "coupled-vector-320-target-spinor-factor-highest-v1",
        "passed": True,
        "highest_weight_doubled": list(HIGHEST),
        "ambient_weight_columns": len(columns),
        "raising_and_trace_rows": len(rows),
        "exact_rank": rank,
        "highest_line_count": len(basis),
        "support_counts": [len(support) for support in supports],
        "basis": supports,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (GAMMA, NULL, FACTORS, Path(spin.__file__),
                          Path(source0.__file__),
                          Path(exact_kernel.__code__.co_filename).resolve(),
                          Path(__file__))},
        "boundary": "Exact abstract eight-dimensional Spin9 spinor highest space in the external gamma-traceless 320 times physical 44+84 factor. Radical spinor pairing, physical frame normalization, coupled degree-one entries and DVR valuations remain open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "columns": len(columns), "rows": len(rows), "rank": rank,
                      "supports": report["support_counts"]}))


if __name__ == "__main__":
    main()
