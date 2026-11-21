#!/usr/bin/env python3
"""Exact abstract two-line scalar source at radical PBW degree zero."""

from __future__ import annotations

import hashlib
import itertools
import json
from collections import Counter, defaultdict
from pathlib import Path

import p06_grade24_h3_type768_highest_gate as spin
from p06_selector_n1_128_right128_total768_highest import exact_kernel, add
from direct_splitting_fourform330_d1_320_theta6_highest import sign

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
SIZE = BASE / "coupled_vector_320_morita_lowtype_size_v1.json"
OUT = BASE / "coupled_vector_320_morita_source_scalar_n0_v1.json"
ZERO = (0, 0, 0, 0)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def weight(items: tuple[int, ...]) -> tuple[int, int, int, int]:
    return tuple(sum(spin.vw(i)[a] for i in items if i < 9) for a in range(4))


def external_roots(kind: str, axes: tuple[int, ...], root: int):
    for slot, old in enumerate(axes):
        if old >= 9:
            continue
        moved = spin.vector_raise(old, root)
        if moved is None:
            continue
        changed = axes[:slot] + (moved[0],) + axes[slot + 1:]
        orientation = sign(changed) if kind == "form" else 1
        if orientation:
            yield tuple(sorted(changed)), orientation * moved[1]


def physical_roots(kind: str, axes: tuple[int, ...], root: int):
    for slot, old in enumerate(axes):
        moved = spin.vector_raise(old, root)
        if moved is None:
            continue
        changed = axes[:slot] + (moved[0],) + axes[slot + 1:]
        orientation = sign(changed) if kind == "84" else 1
        if orientation:
            yield tuple(sorted(changed)), orientation * moved[1]


def main() -> None:
    assert not OUT.exists()
    sized = json.loads(SIZE.read_text())
    assert sized["passed"] and sized["by_radical_degree"][0]["source_even_scalar"] == 2
    externals = [("form", axes) for axes in itertools.combinations(range(11), 4)]
    externals += [("vector", (axis,)) for axis in range(11)]
    physicals = [("44", axes) for axes in itertools.combinations_with_replacement(range(9), 2)]
    physicals += [("84", axes) for axes in itertools.combinations(range(9), 3)]
    columns = [(kind, axes, p_kind, p_axes)
               for kind, axes in externals for p_kind, p_axes in physicals
               if tuple(weight(axes)[i] + weight(p_axes)[i] for i in range(4)) == ZERO]
    assert len(columns) == 877  # 856 traceless columns plus 21 trace weight columns
    rows = defaultdict(dict)
    for column, (kind, axes, p_kind, p_axes) in enumerate(columns):
        for root in range(4):
            for moved, coefficient in external_roots(kind, axes, root):
                add(rows, ("raising", root, kind, moved, p_kind, p_axes), column, coefficient)
            for moved, coefficient in physical_roots(p_kind, p_axes, root):
                add(rows, ("raising", root, kind, axes, p_kind, moved), column, coefficient)
        if p_kind == "44":
            trace = 2 if p_axes == (4, 4) else 1 if sum(p_axes) == 8 else 0
            if trace:
                add(rows, ("trace", kind, axes), column, trace)
    rank, basis = exact_kernel(rows, len(columns))
    assert len(basis) == 2
    assert all(all(sum(value * vector[j] for j, value in row.items()) == 0
                   for row in rows.values()) for vector in basis)
    supports = []
    for vector in basis:
        supports.append([[kind, list(axes), p_kind, list(p_axes), value]
                         for (kind, axes, p_kind, p_axes), value in zip(columns, vector) if value])
    assert all(all(term[0] == "form" and term[2] == "84" for term in basis)
               for basis in supports)
    assert [len(basis) for basis in supports] == [84, 84]
    assert [set(axis for term in basis for axis in term[1] if axis >= 9)
            for basis in supports] == [{9}, {10}]
    assert all(Counter(term[4] for term in basis) == Counter({2: 56, 1: 28})
               for basis in supports)
    assert [[tuple(a for a in term[1] if a < 9), term[3], term[4]]
            for term in supports[0]] == [
                [tuple(a for a in term[1] if a < 9), term[3], term[4]]
                for term in supports[1]]
    report = {
        "schema": "coupled-vector-320-morita-source-scalar-n0-v1",
        "passed": True,
        "radical_degree": 0,
        "weight_zero_ambient_columns": len(columns),
        "raising_and_trace_rows": len(rows),
        "exact_rank": rank,
        "scalar_source_lines": len(basis),
        "basis": supports,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (SIZE, Path(spin.__file__),
                                      Path(exact_kernel.__code__.co_filename).resolve(),
                                      Path(sign.__code__.co_filename).resolve(), Path(__file__))},
        "boundary": "Abstract source scalar basis at radical degree zero only. No physical variance adapter, target Clebsch basis, coupled operator entry, image valuation, or head result.",
    }
    OUT.write_text(json.dumps(report, sort_keys=True, indent=2) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "ambient_columns": len(columns), "rows": len(rows),
                      "rank": rank, "basis_supports": [len(x) for x in supports]}))


if __name__ == "__main__":
    main()
