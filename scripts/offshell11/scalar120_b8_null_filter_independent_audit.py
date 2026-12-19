#!/usr/bin/env python3
"""Independent binary audit of the bounded left-scalar B8 exclusion."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
PBW = ROOT / "results/primitive_scalar_pbw_v2/device.json.bin"
B8 = ROOT / "results/momentum_quartic_scalar_spectrum_v1/device.json.bin"
GATE = ROOT / "results/direct_splitting_scalar120_b8_null_filter_20261031/receipt.json"
OUT = ROOT / "results/direct_splitting_scalar120_b8_null_filter_20261031/independent_audit.json"


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def q_value(mask: int) -> int:
    # The signed weights are generated from parity of Fock-label binary digits.
    weights = tuple(1 - 2 * (int(i).bit_count() & 1) for i in range(16))
    return -sum(weights[i] for i in range(16) if (mask >> i) & 1)


def main() -> None:
    gate = json.loads(GATE.read_text())
    assert gate["passed"]
    pbw = PBW.read_bytes()
    b8 = B8.read_bytes()
    assert pbw[:8] == b"OMEGAPB1" and b8[:8] == b"SCALP4B1"
    n = 1 << 16
    cells = 3_140_062
    # PBW row metadata starts after its 56-byte header. Parse separately from
    # the producer and test the complete packed-row bounds.
    row_metadata = np.frombuffer(pbw, dtype="<u4", count=4 * n, offset=64).reshape(4, n)
    state, first, length, ptr = (x.astype(np.int64) for x in row_metadata)
    assert len(set(int(x) for x in state)) == n
    assert int(length.sum()) == cells
    assert np.all(first + length <= n)
    assert np.all(ptr + length <= cells)
    assert len(b8) == 120 + 8 * cells
    values = np.frombuffer(b8, dtype="<i8", count=cells, offset=120)

    q = np.array([q_value(int(mask)) for mask in state], dtype=np.int16)
    selected = np.flatnonzero(np.abs(q) == 6)
    assert len(selected) == 240
    assert np.count_nonzero(q[selected] == -6) == 120
    assert np.count_nonzero(q[selected] == 6) == 120

    checked = 0
    nonzero_rows = 0
    nonzero_cols = 0
    charge_violations = 0
    total_nonzero = 0
    for row in range(n):
        count = int(length[row])
        start = int(ptr[row])
        v = values[start:start + count]
        cols = np.arange(int(first[row]), int(first[row]) + count)
        if abs(int(q[row])) == 6:
            checked += count
            nonzero_rows += int(np.count_nonzero(v))
        nz = np.flatnonzero(v)
        total_nonzero += len(nz)
        if len(nz):
            col_q = q[cols[nz]]
            nonzero_cols += int(np.count_nonzero(np.abs(col_q) == 6))
            charge_violations += int(np.count_nonzero(col_q != q[row]))

    assert checked == 23_360
    assert nonzero_rows == nonzero_cols == charge_violations == 0
    assert total_nonzero == 1_305_902
    assert gate["q6_matrix_cells_checked_exactly"] == checked
    assert gate["full_matrix_nonzero_cells_scanned_for_charge"] == total_nonzero
    # This probes both row and column exclusion without using Schur theory.
    receipt = {
        "schema": "scalar120-b8-null-filter-independent-audit-v1",
        "passed": True,
        "scope": "Exact saved p²=1 B8 matrix vanishes on and into both q=±6 sectors; global and intrinsic image-lattice implications use the separately stated covariance and polynomial-density argument.",
        "q_minus6_rows": 120,
        "q_plus6_rows": 120,
        "selected_matrix_cells": checked,
        "selected_output_nonzero": nonzero_rows,
        "selected_input_nonzero": nonzero_cols,
        "full_nonzero_cells": total_nonzero,
        "charge_violations": charge_violations,
        "input_sha256": {str(p.relative_to(ROOT)): digest(p) for p in (PBW, B8, GATE)},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(digest(OUT))


if __name__ == "__main__":
    main()
