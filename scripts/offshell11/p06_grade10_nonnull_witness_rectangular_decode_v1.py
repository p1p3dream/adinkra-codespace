#!/usr/bin/env python3
"""Decode selected normalized-nonnull rectangular image coordinates."""

import hashlib
import json
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
SOURCE = BASE / "actual-image-curvature-fourform-grade10-full38-stream-rank.json"
OUT = BASE / "actual-image-curvature-fourform-grade10-nonnull-witness-rectangular-decode-v1.json"
CELLS = (77186, 84200, 892950)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    source = json.loads(SOURCE.read_text())
    states, *_ = fock.load_pbw()
    states = np.array(states, dtype=np.uint32)
    weights = np.array([[1 if not (index >> (4 - axis)) & 1 else -1
                         for axis in range(5)] for index in range(16)], dtype=np.int32)
    occupied = np.array([[int(state >> index & 1) for index in range(16)]
                         for state in states], dtype=np.int32)
    degree = occupied.sum(axis=1)
    weight = occupied @ weights
    key = degree.astype(np.uint64)
    for axis in range(5):
        key |= (weight[:, axis] + 32).astype(np.uint64) << (5 + 6 * axis)
    assert np.all(key[1:] >= key[:-1])
    target = (degree + 2).astype(np.uint64)
    for axis in range(5):
        target |= (weight[:, axis] + 32 + (2 if axis < 3 else 0)).astype(np.uint64) << (5 + 6 * axis)
    start = np.searchsorted(key, target, side="left")
    end = np.searchsorted(key, target, side="right")
    size = np.where(degree <= 14, end - start, 0)
    offset = np.cumsum(size, dtype=np.int64) - size
    assert int(size.sum()) == 1639960
    rows = []
    for cell in CELLS:
        row_index = int(np.searchsorted(offset, cell, side="right") - 1)
        column_index = int(start[row_index] + cell - offset[row_index])
        row_state, column_state = int(states[row_index]), int(states[column_index])
        assert offset[row_index] <= cell < offset[row_index] + size[row_index]
        assert row_state ^ 1 in range(65536)
        rows.append({"cell": cell, "rectangular_row_index": row_index,
                     "rectangular_column_index": column_index,
                     "rectangular_row_state": row_state,
                     "rectangular_column_state": column_state,
                     "row_charge": fock.charge(row_state),
                     "column_charge": fock.charge(column_state),
                     "row_degree": int(degree[row_index]),
                     "column_degree": int(degree[column_index]),
                     "row_weight": weight[row_index].tolist(),
                     "column_weight": weight[column_index].tolist(),
                     "null_right_q_preimage_candidate": row_state ^ 1,
                     "null_right_q_image": sorted(right_q.right_charge_input(row_state ^ 1).items())})
    assert [r["rectangular_row_state"] for r in rows] == [59536, 40672, 27030]
    assert [r["rectangular_column_state"] for r in rows] == [38632, 40681, 27039]
    assert [r["null_right_q_preimage_candidate"] for r in rows] == [59537, 40673, 27031]
    for sign in ("plus", "minus"):
        assert [row["cell"] for row in source["branches"][sign]["image_witnesses"]] == list(CELLS)
    receipt = {"schema": "p06-grade10-nonnull-witness-rectangular-decode-v1", "passed": True,
               "rows": rows, "matrix_cells": int(size.sum()),
               "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in (SOURCE, fock.PBW)},
               "scope": "Exact p=z normalized-nonnull rectangular witness decode and candidate null right-Q preimages. These coordinates do not themselves certify null selector rows or ambient correction compatibility."}
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
