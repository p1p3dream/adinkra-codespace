#!/usr/bin/env python3
"""Independently invert normalized-nonnull CUDA rectangular Fhat cell indices."""

import bisect
import hashlib
import json
from pathlib import Path

import p06_grade24_h3_f1_probe as fock

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
RANK = BASE / "actual-image-curvature-fourform-grade10-full38-stream-rank.json"
PBW = ROOT / "results/primitive_scalar_pbw_v2/device.json.bin"
CUDA = ROOT / "cuda/scalar_constraint_weight_basis.cuh"
OUT = BASE / "actual-image-curvature-fourform-grade10-fhat-witness-cell-decode-independent-v1.json"
CELLS = (77186, 84200, 892950)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def weight_key(state):
    degree = state.bit_count()
    weights = [0] * 5
    for i in range(16):
        if state >> i & 1:
            for a in range(5):
                weights[a] += 1 - 2 * ((i >> (4-a)) & 1)
    return degree | sum((w + 32) << (5 + 6*a) for a, w in enumerate(weights)), weights


def main():
    assert not OUT.exists()
    rank = json.loads(RANK.read_text())
    assert rank["passed"]
    states, _, _, _, _ = fock.load_pbw()
    assert len(states) == 65536 and len(set(states)) == 65536
    keys = [weight_key(s)[0] for s in states]
    assert keys == sorted(keys)
    sizes = []
    starts = []
    offset = [0]
    for state in states:
        key, weights = weight_key(state)
        degree = state.bit_count()
        if degree + 2 > 16:
            first = count = 0
        else:
            shifted = [weights[a] + (2 if a < 3 else 0) for a in range(5)]
            target = degree + 2 | sum((w + 32) << (5 + 6*a) for a, w in enumerate(shifted))
            first = bisect.bisect_left(keys, target)
            count = bisect.bisect_right(keys, target) - first
        starts.append(first)
        sizes.append(count)
        offset.append(offset[-1] + count)
    assert offset[-1] == 1639960
    decoded = []
    for cell in CELLS:
        row = bisect.bisect_right(offset, cell) - 1
        assert offset[row] <= cell < offset[row+1]
        column = starts[row] + cell - offset[row]
        source, target = states[row], states[column]
        assert target.bit_count() == source.bit_count() + 2
        sw = weight_key(source)[1]
        tw = weight_key(target)[1]
        assert [tw[a] - sw[a] for a in range(5)] == [2, 2, 2, 0, 0]
        decoded.append({"cell": cell, "row_index": row, "row_offset": offset[row],
                        "source_state": source, "target_state": target,
                        "source_charge": fock.charge(source), "target_charge": fock.charge(target),
                        "right_q_preimage_candidate": source ^ 1})
    assert [(e["source_state"], e["target_state"]) for e in decoded] == [
        (59536, 38632), (40672, 40681), (27030, 27039)]
    report = {"schema": "p06-grade10-fhat-witness-cell-decode-independent-v1",
              "passed": True, "rectangular_cells": offset[-1], "decoded": decoded,
              "bindings": {str(p.relative_to(ROOT)): sha(p) for p in (RANK, PBW, CUDA)},
              "scope": "Independent inversion of three normalized-nonnull longitudinal120 CUDA weight-sorted rectangular cell offsets into literal Fhat source/target Fock states and charges. Right-Q preimages are candidates only. These cells do not by themselves certify null-selector rows or correction cleanliness."}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))


if __name__ == "__main__":
    main()
