#!/usr/bin/env python3
"""Bounded raw h12 charge-one row search on the selected 14D source span."""

import hashlib
import json
import struct
from fractions import Fraction
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as fock
from p06_grade10_full38_post_h4_intersection import rank
from p06_grade10_h12_full21_row0_2_dual_independent_v1 import transform
from p06_grade14_h8_q1_dual_target_probe import allowed_masks


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
CACHE = BASE / "actual-image-curvature-fourform-grade10-h12-formal-source-cache-v1.json"
BINDER = BASE / "actual-image-curvature-fourform-grade10-h12-row0-2-necessary-binder-v1.json"
SOURCE = BASE / "actual-image-curvature-fourform-grade10-full38-stream-rank.json"
GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
OUT = BASE / "actual-image-curvature-fourform-grade10-h12-charge1-row-search-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    blob = path.read_bytes()
    assert blob[:8] == b"P06F14I1"
    count = struct.unpack_from("<I", blob, 8)[0]
    assert len(blob) == 12 + 12 * count
    return dict(struct.unpack_from("<Iq", blob, 12 + 12 * i) for i in range(count))


def main():
    cache, binder, source = [json.loads(p.read_text()) for p in (CACHE, BINDER, SOURCE)]
    assert cache["passed"] and binder["passed"] and source["passed"]
    formal = {}
    entries = cache["entries"]
    assert len(entries) == 21
    for item in entries:
        path = ROOT / item["path"]
        assert sha(path) == item["sha256"]
        formal[item["index"]] = read(path)
    gamma_blob = GAMMA.read_bytes()
    assert gamma_blob[:8] == b"SQPGATE1"
    gamma = np.frombuffer(gamma_blob, dtype="<i2", count=11 * 32 * 32, offset=72).astype(np.int64).reshape(11, 32, 32)
    clifford = gamma[0] @ (gamma[1] + gamma[6])
    local = []
    for matrix in (np.eye(32, dtype=np.int64) + clifford,
                   np.eye(32, dtype=np.int64) - clifford):
        local.append([(int(matrix[i, i]), int(matrix[16 + i, i]),
                       int(matrix[i, 16 + i]), int(matrix[16 + i, 16 + i]))
                      for i in range(16)])
    states, starts, sizes, offsets, matrix = fock.load_pbw()
    reverse = {}
    for i, state in enumerate(states):
        for j in range(sizes[i]):
            index = starts[i] + j
            out = states[index]
            raw = matrix[offsets[i] + j]
            assert raw % 256 == 0
            value = raw // 256 + (660 if index == i else 0)
            if value and abs(fock.charge(out)) == 1:
                reverse.setdefault(out, []).append((state, value))
    charge_one = sorted(out for out, row in reverse.items() if row == [(out, 660)])
    assert len(charge_one) == 22880
    outputs = sorted(set([2, 32771] + charge_one[:12] +
                         [charge_one[i * (len(charge_one) - 1) // 23] for i in range(24)]))
    branches = {sign: [[Fraction(x) for x in vector]
                       for vector in binder["branches"][sign]["remaining_source_basis"]]
                for sign in ("plus", "minus")}
    witnesses = {sign: [[sum(Fraction(w["row"][i]) * vector[i] for i in range(38))
                          for vector in branches[sign]]
                         for w in source["branches"][sign]["image_witnesses"]]
                 for sign in ("plus", "minus")}
    assert all(rank(witnesses[sign], 14) == 3 for sign in branches)
    selected = []
    rows = []
    for out in outputs:
        row = [0] * 38
        dual_cache = {}
        for item in entries:
            index = item["index"]
            degree, n = item["formal_degree"], item["radical_degree"]
            key = (degree, n)
            if key not in dual_cache:
                unit = {}
                for mask in allowed_masks(32768, out, degree):
                    factor, target = fock.direct_term_action(mask, 32768)
                    if factor:
                        assert target == out
                        unit[mask] = -660 * factor
                if unit:
                    split = transform(unit, local[0], n)
                    dual_cache[key] = transform(split, local[1]) if split else {}
                else:
                    dual_cache[key] = {}
            dual = dual_cache[key]
            numerator = sum(value * dual.get(mask, 0) for mask, value in formal[index].items())
            divisor = 1 << (degree // 2 + 1)
            assert numerator % divisor == 0
            row[index] = numerator // divisor
        if out == 2:
            saved = binder["full38_raw_target_row"]
            assert row == saved
        old_rank = {sign: rank([[sum(r[i] * v[i] for i in range(38)) for v in branches[sign]]
                                for r in selected], 14) for sign in branches}
        new_selected = selected + [row]
        new_rank = {}
        intersection = {}
        for sign in branches:
            projected = [[sum(r[i] * v[i] for i in range(38)) for v in branches[sign]]
                         for r in new_selected]
            new_rank[sign] = rank(projected, 14)
            intersection[sign] = new_rank[sign] + 3 - rank(projected + witnesses[sign], 14)
        selected = new_selected
        rows.append({"input": 0, "output": out, "full38_raw_target_row": row,
                     "new_raw_rank": new_rank, "image_rowspace_intersection_dimension": intersection})
        print(out, new_rank, intersection, flush=True)
    result = {
        "schema": "p06-grade10-h12-charge1-bounded-raw-row-search-v1",
        "passed": True,
        "selected_output_count": len(rows),
        "rows": rows,
        "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in (CACHE, BINDER, SOURCE, GAMMA, fock.PBW)},
        "scope": "Bounded raw target-row search on literal input zero and absolute-charge-one diagonal Fhat outputs. Rowspace intersection with normalized nonnull Fhat witnesses is source linear algebra only. Ambient h11 correction is certified only for output two, not for other rows; no extra selector reduction follows from the sampled rows.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
