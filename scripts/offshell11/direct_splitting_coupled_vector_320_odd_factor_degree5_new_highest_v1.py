#!/usr/bin/env python3
"""Exact degree-five new odd-factor highest spaces for the two radical irreps."""

from __future__ import annotations

import hashlib
import itertools
import json
from collections import defaultdict
from pathlib import Path

import direct_splitting_coupled_vector_320_morita_source_scalar_n0_v1 as source0
import p06_grade24_h3_type768_highest_gate as spin
from p06_selector_n1_128_right128_total768_highest import add, exact_kernel


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
GAMMA = BASE / "coupled_vector_320_abstract_spin9_gamma_v1.json"
FACTORS = BASE / "coupled_vector_320_morita_factorized_scalar_v1.json"
OUT = BASE / "coupled_vector_320_odd_factor_degree5_new_highest_v1.json"
WEIGHTS = ((3, 3, 3, 3), (5, 1, 1, 1), (5, 3, 1, 1))


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def trace44(axes: tuple[int, ...]) -> int:
    return 2 if axes == (4, 4) else 1 if sum(axes) == 8 else 0


def source_solve(weight, expected, gamma):
    externals = [("form", axes) for axes in itertools.combinations(range(11), 4)]
    externals += [("vector", (axis,)) for axis in range(11)]
    columns = [(kind, axes, v, a) for kind, axes in externals
               for v in range(9) for a in range(16)
               if tuple(source0.weight(axes)[i] + spin.vw(v)[i] + spin.sw(a)[i]
                        for i in range(4)) == weight]
    rows = defaultdict(dict)
    for col, (kind, axes, v, a) in enumerate(columns):
        for root in range(4):
            for moved, value in source0.external_roots(kind, axes, root):
                add(rows, ("raise", root, kind, moved, v, a), col, value)
            moved_v = spin.vector_raise(v, root)
            if moved_v:
                add(rows, ("raise", root, kind, axes, moved_v[0], a),
                    col, moved_v[1])
            moved_a = spin.spin_raise(a, root)
            if moved_a is not None:
                add(rows, ("raise", root, kind, axes, v, moved_a), col, 1)
        for output in range(16):
            add(rows, ("physical128_trace", kind, axes, output), col,
                gamma[v][output][a])
    rank, basis = exact_kernel(rows, len(columns))
    assert len(basis) == expected and rank + expected == len(columns)
    assert all(all(sum(value * line[j] for j, value in row.items()) == 0
                   for row in rows.values()) for line in basis)
    supports = [[[kind, list(axes), v, a, value]
                 for (kind, axes, v, a), value in zip(columns, line) if value]
                for line in basis]
    return {"weight_doubled": list(weight), "ambient_columns": len(columns),
            "constraint_rows": len(rows), "exact_rank": rank,
            "highest_lines": len(basis),
            "supports": [len(line) for line in supports], "basis": supports}


def target_solve(weight, expected, gamma):
    physicals = [("44", axes) for axes in
                 itertools.combinations_with_replacement(range(9), 2)]
    physicals += [("84", axes) for axes in itertools.combinations(range(9), 3)]
    columns = [(v, copy, a, kind, axes) for v in range(11)
               for copy in range(2) for a in range(16)
               for kind, axes in physicals
               if tuple((spin.vw(v)[i] if v < 9 else 0) + spin.sw(a)[i]
                        + source0.weight(axes)[i]
                        for i in range(4)) == weight]
    rows = defaultdict(dict)
    for col, (v, copy, a, kind, axes) in enumerate(columns):
        for root in range(4):
            if v < 9:
                moved = spin.vector_raise(v, root)
                if moved:
                    add(rows, ("raise", root, moved[0], copy, a, kind, axes),
                        col, moved[1])
            moved_a = spin.spin_raise(a, root)
            if moved_a is not None:
                add(rows, ("raise", root, v, copy, moved_a, kind, axes), col, 1)
            for moved_axes, value in source0.physical_roots(kind, axes, root):
                add(rows, ("raise", root, v, copy, a, kind, moved_axes),
                    col, value)
        if v < 9:
            for output in range(16):
                add(rows, ("external320_trace", copy, output, kind, axes),
                    col, (1 if copy == 0 else -1) * gamma[v][output][a])
        elif (v == 9 and copy == 1) or (v == 10 and copy == 0):
            add(rows, ("external320_trace", 1 - copy, a, kind, axes), col, 1)
        if kind == "44":
            add(rows, ("physical44_trace", v, copy, a), col, trace44(axes))
    rank, basis = exact_kernel(rows, len(columns))
    assert len(basis) == expected and rank + expected == len(columns)
    assert all(all(sum(value * line[j] for j, value in row.items()) == 0
                   for row in rows.values()) for line in basis)
    supports = [[[v, copy, a, kind, list(axes), value]
                 for (v, copy, a, kind, axes), value in zip(columns, line)
                 if value] for line in basis]
    return {"weight_doubled": list(weight), "ambient_columns": len(columns),
            "constraint_rows": len(rows), "exact_rank": rank,
            "highest_lines": len(basis),
            "supports": [len(line) for line in supports], "basis": supports}


def main() -> None:
    assert not OUT.exists()
    factors = json.loads(FACTORS.read_text())
    gamma_receipt = json.loads(GAMMA.read_text())
    assert factors["passed"] and gamma_receipt["passed"]
    gamma = [[[0 for _ in range(16)] for _ in range(16)] for _ in range(9)]
    for v, a, b, value in gamma_receipt["nonzero_gamma_entries"]:
        gamma[v][b][a] = value
    source_expected = {tuple(row[:4]): row[4] for row in
                       factors["factor_decompositions"]["source_external_physical_odd"]}
    target_expected = {tuple(row[:4]): row[4] for row in
                       factors["factor_decompositions"]["target_external_physical_even"]}
    sources = []
    targets = []
    for weight in WEIGHTS:
        sources.append(source_solve(weight, source_expected[weight], gamma))
        targets.append(target_solve(weight, target_expected[weight], gamma))
    report = {
        "schema": "coupled-vector-320-odd-factor-degree3-highest-v1",
        "passed": True,
        "source": sources,
        "target": targets,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (GAMMA, FACTORS, Path(source0.__file__),
                          Path(spin.__file__),
                          Path(exact_kernel.__code__.co_filename).resolve(),
                          Path(__file__))},
        "boundary": "Exact abstract highest spaces for the two degree-five odd factor types. Physical frame, operator block, radical off-diagonal couplings and regular-DVR valuation remain open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "source": [(x["ambient_columns"], x["exact_rank"],
                                  x["highest_lines"]) for x in sources],
                      "target": [(x["ambient_columns"], x["exact_rank"],
                                  x["highest_lines"]) for x in targets]}))


if __name__ == "__main__":
    main()
