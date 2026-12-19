#!/usr/bin/env python3
"""Verify every physical 84 basis column in the active Fock module."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import vector_grade14_transverse_scalar_coordinate_charge_dual as adapter

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_physical84_active_join_v1.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def image(column: dict[int, tuple[int, int]], rows: list[dict[int, tuple[int, int]]]):
    result = {}
    for physical, row in enumerate(rows):
        value = (0, 0)
        for state, coefficient in column.items():
            if state in row:
                value = adapter.zadd(value, adapter.zmul(row[state], coefficient))
        if value != (0, 0):
            result[physical] = value
    return result


def main() -> None:
    assert not OUT.exists()
    assert sha(adapter.JOIN) == adapter.JOIN_SHA
    rows, columns = adapter.read_join()
    supports = []
    for physical in range(44, 128):
        column = columns[physical]
        assert column and all(state.bit_count() % 2 == 0 for state in column)
        assert image(column, rows) == {physical: (192, 0)}
        supports.append(len(column))
    changed = dict(columns[44])
    state = next(iter(changed))
    changed[state] = adapter.zadd(changed[state], (1, 0))
    assert image(changed, rows) != {44: (192, 0)}
    report = {
        "schema": "coupled-vector-320-physical84-active-join-v1",
        "passed": True,
        "physical84_columns_checked": 84,
        "active_fock_dimension": 256,
        "even_parity_only": True,
        "left_inverse_composition_scale": 192,
        "inverse_column_total_support": sum(supports),
        "inverse_column_support_range": [min(supports), max(supports)],
        "one_coefficient_mutation_detected": True,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (adapter.JOIN, Path(adapter.__file__), Path(__file__))},
        "boundary": "Complete 84-column physical-to-active-Fock basis join in the archived normalization. Combined with the transverse contraction, it fixes the active 84 factor of both degree-zero source lines. Null-leg variance, target 128 Clebsch frame, coupled matrix, and integral lattice are still open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "columns": 84, "scale": 192, "support": sum(supports)}))


if __name__ == "__main__":
    main()
