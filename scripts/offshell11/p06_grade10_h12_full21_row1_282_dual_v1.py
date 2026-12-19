#!/usr/bin/env python3
"""Complete full21 h12 dual for the alternate-input hidden-line witness."""

import hashlib
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q
from p06_grade14_h8_q1_dual_target_probe import allowed_masks
from p06_grade10_h12_full21_row0_2_dual_independent_v1 import transform
from p06_grade10_h12_selected11_full21_input0_raw_rank_v2 import (
    BASE, BASIS, CACHE, GAMMA, ROOT, read_formal, sha
)
from p06_grade10_selected11_height_quotient_independent_v1 import dot, nullspace, rank


PRIMARY = BASE / "actual-image-curvature-fourform-grade10-h12-selected11-full21-input0-raw-rank-v2.json"
HIDDEN = BASE / "actual-image-curvature-fourform-grade10-h12-selected11-hidden-line-input1-probe-v1.json"
IMAGE = BASE / "actual-image-curvature-fourform-grade10-selected11-image-quotient-preflight-v1.json"
OUT = BASE / "actual-image-curvature-fourform-grade10-h12-full21-row1-282-dual-v1.json"


def main():
    assert not OUT.exists()
    cache, selected, primary, hidden, image = [json.loads(path.read_text()) for path in
                                               (CACHE, BASIS, PRIMARY, HIDDEN, IMAGE)]
    assert all(x["passed"] for x in (cache, selected, primary, hidden, image))
    states, starts, sizes, offsets, matrix = fock.load_pbw()
    inverse = {state: index for index, state in enumerate(states)}
    output = 282
    output_index = inverse[output]
    reverse = []
    for index, state in enumerate(states):
        j = output_index - starts[index]
        if not 0 <= j < sizes[index]:
            continue
        raw = matrix[offsets[index] + j]
        assert raw % 256 == 0
        factor = raw // 256 + (660 if index == output_index else 0)
        if factor:
            reverse.append((state, factor))
    assert len(reverse) == 7
    q = right_q.right_charge_input(1)
    assert q == {0: -2, 32769: 1}
    gamma = np.frombuffer(GAMMA.read_bytes(), dtype="<i2", count=11 * 32 * 32,
                          offset=72).astype(np.int64).reshape(11, 32, 32)
    c = gamma[0] @ (gamma[1] + gamma[6])
    local = []
    for mat in (np.eye(32, dtype=np.int64) + c,
                np.eye(32, dtype=np.int64) - c):
        local.append([(int(mat[i, i]), int(mat[16 + i, i]),
                       int(mat[i, 16 + i]), int(mat[16 + i, 16 + i]))
                      for i in range(16)])
    duals = {}
    full = [0] * 38
    metadata = []
    for entry in cache["entries"]:
        index, degree, n = entry["index"], entry["formal_degree"], entry["radical_degree"]
        key = (degree, n)
        if key not in duals:
            unit = defaultdict(int)
            for initial, qfactor in q.items():
                for middle, ffactor in reverse:
                    for mask in allowed_masks(initial, middle, degree):
                        factor, target = fock.direct_term_action(mask, initial)
                        if factor:
                            assert target == middle
                            unit[mask] += qfactor * ffactor * factor
            unit = {mask: value for mask, value in unit.items() if value}
            split = transform(unit, local[0], n) if unit else {}
            formal_dual = transform(split, local[1]) if split else {}
            duals[key] = formal_dual
            print("dual", key, len(unit), len(split), len(formal_dual), flush=True)
        formal = read_formal(entry)
        numerator = sum(value * duals[key].get(mask, 0)
                        for mask, value in formal.items())
        divisor = 1 << (degree // 2 + 1)
        assert numerator % divisor == 0, index
        full[index] = numerator // divisor
        metadata.append({"index": index, "raw_target_value": full[index],
                         "formal_support": len(formal), "dual_support": len(duals[key])})
        print(index, full[index], flush=True)
    branches = {}
    for sign in ("plus", "minus"):
        source_basis = [[Fraction(x) for x in vector]
                        for vector in selected["branches"][sign]["remaining_full38_source_basis"]]
        projected = [dot(full, vector) for vector in source_basis]
        h12_rows = [[Fraction(x) for x in row] for row in
                    primary["branches"][sign]["complete_input0_h12_pivot_rows_on_selected11"]]
        witness = [[Fraction(x) for x in row] for row in
                   image["branches"][sign]["image_witness_rows_on_selected11"]]
        assert rank(h12_rows, 11) == 8 and rank(h12_rows + [projected], 11) == 9
        kernel = nullspace(h12_rows + [projected], 11)
        assert len(kernel) == 2
        image_rank = rank([[dot(row, vector) for vector in kernel] for row in witness], 2)
        line = hidden["branches"][sign]["primitive_full38_source_line"]
        value = dot(full, line)
        assert value == hidden["branches"][sign]["outputs"]["1"]["first_nonzero_cells"][0][1]
        branches[sign] = {
            "projected_row_on_selected11": [str(x) for x in projected],
            "row_value_on_primitive_hidden_line": str(value),
            "input0_plus_new_row_raw_rank": 9,
            "nonnull_fhat_rank_on_raw_kernel": image_rank,
        }
    report = {
        "schema": "p06-grade10-h12-full21-row1-282-dual-v1",
        "passed": True,
        "unit_input_output": [1, output],
        "right_q": sorted(q.items()),
        "full_fhat_reverse": reverse,
        "source_rows": metadata,
        "full38_raw_target_row": full,
        "branches": branches,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (CACHE, BASIS, PRIMARY, HIDDEN, IMAGE, GAMMA, fock.PBW,
                          *(ROOT / entry["path"] for entry in cache["entries"]))},
        "scope": "Exact complete 21-channel, unfiltered full-PBW h12 literal row1 to282, all output charges retained in Fhat reverse. The row separates the one-dimensional input-zero-plus-two-h14 raw kernel in both signs and agrees with direct forward source stream. Raw target only; ambient h11 correction quotient remains open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
