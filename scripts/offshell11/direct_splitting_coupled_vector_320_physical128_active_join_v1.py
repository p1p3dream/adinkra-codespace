#!/usr/bin/env python3
"""Verify every physical gravitino-128 basis column in the active Fock module."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import direct_splitting_coupled_vector_320_physical84_active_join_v1 as prior
import vector_grade14_transverse_scalar_coordinate_charge_dual as adapter

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_physical128_active_join_v1.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    assert not OUT.exists()
    assert sha(adapter.JOIN) == adapter.JOIN_SHA
    rows, columns = adapter.read_join()
    supports = []
    for physical in range(128, 256):
        column = columns[physical]
        assert column and all(state.bit_count() % 2 == 1 for state in column)
        assert prior.image(column, rows) == {physical: (192, 0)}
        supports.append(len(column))
    changed = dict(columns[128])
    state = next(iter(changed))
    changed[state] = adapter.zadd(changed[state], (1, 0))
    assert prior.image(changed, rows) != {128: (192, 0)}
    report = {
        "schema": "coupled-vector-320-physical128-active-join-v1",
        "passed": True,
        "physical128_columns_checked": 128,
        "active_fock_dimension": 256,
        "odd_parity_only": True,
        "left_inverse_composition_scale": 192,
        "inverse_column_total_support": sum(supports),
        "inverse_column_support_range": [min(supports), max(supports)],
        "one_coefficient_mutation_detected": True,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (adapter.JOIN, Path(adapter.__file__), Path(prior.__file__),
                          Path(__file__))},
        "boundary": "Complete 128-column physical-to-active-Fock basis join in the archived normalization. External gamma-traceless 128 frame and invariant pairing, two null-leg scales, coupled 2-by-2 entries, and integral lattice remain open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "columns": 128, "scale": 192, "support": sum(supports)}))


if __name__ == "__main__":
    main()
