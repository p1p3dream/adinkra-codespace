#!/usr/bin/env python3
"""Exact degree-four five even types highest spaces in the even source and odd target."""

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
OUT = BASE / "coupled_vector_320_even_factor_degree4_highest_v1.json"
WEIGHTS = ((2, 2, 2, 2), (4, 0, 0, 0), (4, 2, 0, 0),
           (4, 2, 2, 2), (4, 4, 0, 0))


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def trace44(axes: tuple[int, ...]) -> int:
    return 2 if axes == (4, 4) else 1 if sum(axes) == 8 else 0


def source_solve(weight: tuple[int, ...], expected: int):
    externals = [("form", axes) for axes in itertools.combinations(range(11), 4)]
    externals += [("vector", (axis,)) for axis in range(11)]
    physicals = [("44", axes) for axes in
                 itertools.combinations_with_replacement(range(9), 2)]
    physicals += [("84", axes) for axes in itertools.combinations(range(9), 3)]
    columns = [(kind, axes, p_kind, p_axes)
               for kind, axes in externals for p_kind, p_axes in physicals
               if tuple(source0.weight(axes)[i] + source0.weight(p_axes)[i]
                        for i in range(4)) == weight]
    rows = defaultdict(dict)
    for col, (kind, axes, p_kind, p_axes) in enumerate(columns):
        for root in range(4):
            for moved, value in source0.external_roots(kind, axes, root):
                add(rows, ("raise", root, kind, moved, p_kind, p_axes), col, value)
            for moved, value in source0.physical_roots(p_kind, p_axes, root):
                add(rows, ("raise", root, kind, axes, p_kind, moved), col, value)
        if p_kind == "44":
            add(rows, ("physical44_trace", kind, axes), col, trace44(p_axes))
    rank, basis = exact_kernel(rows, len(columns))
    assert len(basis) == expected and rank + expected == len(columns)
    assert all(all(sum(value * line[j] for j, value in row.items()) == 0
                   for row in rows.values()) for line in basis)
    supports = [[[kind, list(axes), p_kind, list(p_axes), value]
                 for (kind, axes, p_kind, p_axes), value in zip(columns, line)
                 if value] for line in basis]
    return {"weight_doubled": list(weight), "ambient_columns": len(columns),
            "constraint_rows": len(rows), "exact_rank": rank,
            "highest_lines": len(basis),
            "supports": [len(line) for line in supports], "basis": supports}


def target_solve(weight: tuple[int, ...], expected: int, gamma):
    columns = [(v, copy, a, u, b) for v in range(11) for copy in range(2)
               for a in range(16) for u in range(9) for b in range(16)
               if tuple((spin.vw(v)[i] if v < 9 else 0) + spin.sw(a)[i]
                        + spin.vw(u)[i] + spin.sw(b)[i]
                        for i in range(4)) == weight]
    rows = defaultdict(dict)
    for col, (v, copy, a, u, b) in enumerate(columns):
        for root in range(4):
            if v < 9:
                moved = spin.vector_raise(v, root)
                if moved:
                    add(rows, ("raise", root, moved[0], copy, a, u, b),
                        col, moved[1])
            moved_a = spin.spin_raise(a, root)
            if moved_a is not None:
                add(rows, ("raise", root, v, copy, moved_a, u, b), col, 1)
            moved_u = spin.vector_raise(u, root)
            if moved_u:
                add(rows, ("raise", root, v, copy, a, moved_u[0], b),
                    col, moved_u[1])
            moved_b = spin.spin_raise(b, root)
            if moved_b is not None:
                add(rows, ("raise", root, v, copy, a, u, moved_b), col, 1)
        if v < 9:
            for output in range(16):
                add(rows, ("external320_trace", copy, output, u, b), col,
                    (1 if copy == 0 else -1) * gamma[v][output][a])
        elif (v == 9 and copy == 1) or (v == 10 and copy == 0):
            add(rows, ("external320_trace", 1 - copy, a, u, b), col, 1)
        for output in range(16):
            add(rows, ("physical128_trace", v, copy, a, output), col,
                gamma[u][output][b])
    rank, basis = exact_kernel(rows, len(columns))
    assert len(basis) == expected and rank + expected == len(columns)
    assert all(all(sum(value * line[j] for j, value in row.items()) == 0
                   for row in rows.values()) for line in basis)
    supports = [[[v, copy, a, u, b, value]
                 for (v, copy, a, u, b), value in zip(columns, line)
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
                       factors["factor_decompositions"]["source_external_physical_even"]}
    target_expected = {tuple(row[:4]): row[4] for row in
                       factors["factor_decompositions"]["target_external_physical_odd"]}
    sources = []
    targets = []
    for weight in WEIGHTS:
        sources.append(source_solve(weight, source_expected[weight]))
        targets.append(target_solve(weight, target_expected[weight], gamma))
    report = {
        "schema": "coupled-vector-320-even-factor-36-84-highest-v1",
        "passed": True,
        "source": sources,
        "target": targets,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (GAMMA, FACTORS, Path(source0.__file__),
                          Path(spin.__file__),
                          Path(exact_kernel.__code__.co_filename).resolve(),
                          Path(__file__))},
        "boundary": "Exact abstract highest-vector bases for the five degree-four radical irreps. The physical frame and active-factor operator maps for these types remain open; no full degree-two scalar block, DVR valuation, or irreducibility follows.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "source": [(x["ambient_columns"], x["exact_rank"],
                                  x["highest_lines"]) for x in sources],
                      "target": [(x["ambient_columns"], x["exact_rank"],
                                  x["highest_lines"]) for x in targets]}))


if __name__ == "__main__":
    main()
