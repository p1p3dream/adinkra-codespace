#!/usr/bin/env python3
"""Exclude an unchanged-law strict chain map for the new component bridge."""

import hashlib
import json
import struct
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
P04 = ROOT / "docs/11d-offshell-work/P04/first-slice-20261030"
P06 = ROOT / "docs/11d-offshell-work/P06"
inputs = [
    P04 / "p04-defect.bin",
    P04 / "p04-rank.json",
    P04 / "exact-rank.json",
    P04 / "kernel-basis-i8.bin",
    P06 / "psi-transverse-144-stream-v1/full320-seal.json",
    P06 / "actual-image-metric-rank55.json",
    P06 / "a3-q1-theta18-image-v1/seal.json",
]
defect = inputs[0].read_bytes()
assert len(defect) == 352 * 352 * 4
rank = json.loads(inputs[1].read_text())
exact = json.loads(inputs[2].read_text())
bridge = json.loads(inputs[4].read_text())
assert rank["schema"] == "offshell11-p04-first-slice-defect-rank-v1"
assert rank["quotient_input_columns"] == 320 and rank["gauge_input_boundary_nonzero"] == 0
assert rank["quotient_block_nonzero"] == 1790
assert all(item["rank"] == 145 for item in rank["modular_ranks"])
assert exact["rational_rank_upper"] == 145 and exact["kernel_dimension"] == 175
assert bridge["passed"]
first = None
count = 0
for row in range(32, 352):
    for col in range(32, 352):
        value = struct.unpack_from("<i", defect, 4 * (row * 352 + col))[0]
        if value:
            count += 1
            if first is None:
                first = [row, col, value]
assert count == 1790 and first is not None

report = {
    "schema": "p06-full320-frozen-law-chainmap-no-go-v1",
    "passed": True,
    "charge_pair": [0, 0],
    "momentum": "p=e0, nonnull",
    "old_fermion_quotient_dimension": 320,
    "old_fermion_closure_defect_rank": 145,
    "old_fermion_closure_defect_nonzero_cells": count,
    "first_nonzero_full_matrix_row_col_value": first,
    "component_bridge_generic_nonnull_graded_rank": [175, 320],
    "logic": "If an injective old-component bridge T intertwines the frozen old supercharge maps with the strict charges on I_sigma, then T times every old anticommutator defect vanishes. Injectivity forces every old defect to vanish. The displayed 320-quotient charge-pair defect has exact rank 145, contradiction.",
    "input_sha256": {str(path.relative_to(ROOT)): hashlib.sha256(path.read_bytes()).hexdigest() for path in inputs},
    "scope": "Excludes a strict Q chain map that retains the certified injective component bridge and leaves the frozen old laws unchanged, even at one nonnull momentum. It does not exclude auxiliary fields, modified laws, equation quotients, or a different bridge.",
}
target = P06 / "actual-image-full320-frozen-law-chainmap-no-go.json"
target.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
print(hashlib.sha256(target.read_bytes()).hexdigest())
