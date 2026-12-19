#!/usr/bin/env python3
"""Targeted exact theta21 30001 highest-kernel generation for psi q2."""

from __future__ import annotations

import hashlib
import json
import struct
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
from generate_level18_direct_kernels import (
    PRIME, RAISE, ROOTS, half_groups, highest, primitive_integer_nullspace,
    sparse_echelon, weight_basis,
)
from p06_psi_gamma_traceless_highest import WEIGHTS, source_step


OUT = ROOT / "data/eleven_dimensional_spinor_bridge"
RECEIPT = ROOT / "docs/11d-offshell-work/P06/actual-image-psi-q2-theta21-30001-kernels.json"


def raising_rows(left, right):
    target = highest("30001")
    source = weight_basis(21, target, left, right)
    if len(source) != 9536:
        raise AssertionError(f"theta21 30001 basis drift: {len(source)}")
    blocks, count = [], 0
    for root in range(5):
        raised = tuple(target[i] + ROOTS[root][i] for i in range(5))
        basis = weight_basis(21, raised, left, right)
        blocks.append({mask: count + i for i, mask in enumerate(basis)})
        count += len(basis)
    rows = [{} for _ in range(count)]
    for column, mask in enumerate(source):
        for root in range(5):
            for lower in range(32):
                upper = RAISE[root][lower]
                if upper < 0 or not(mask >> lower & 1) or mask >> upper & 1:
                    continue
                output = (mask ^ (1 << lower)) | (1 << upper)
                low, high = sorted((lower, upper))
                interval = 0 if high == low + 1 else ((1 << high) - 1) ^ ((1 << (low + 1)) - 1)
                sign = -1 if (mask & interval).bit_count() & 1 else 1
                rows[blocks[root][output]][column] = sign
    return source, rows


def main():
    started = time.time()
    left, right = half_groups(0), half_groups(16)
    source, rows = raising_rows(left, right)
    built = time.time()
    print(f"theta21 30001: {len(source)} columns, {len(rows)} raising rows, "
          f"{sum(map(len, rows))} nonzeros; reducing", flush=True)
    pivots, max_width = sparse_echelon(rows, len(source), PRIME)
    reduced = time.time()
    print(f"modular rank {len(pivots)}, nullity {len(source)-len(pivots)}, "
          f"max pivot width {max_width}; reconstructing", flush=True)
    free, vectors = primitive_integer_nullspace(rows, len(source), pivots, PRIME)
    assert len(vectors) == 2
    mutant_column = next(i for i, value in enumerate(vectors[0]) if value)
    mutation_failures = sum(row.get(mutant_column, 0) != 0 for row in rows)
    assert mutation_failures > 0
    outputs = []
    for copy, vector in enumerate(vectors, 1):
        state = {mask: value for mask, value in zip(source, vector) if value}
        assert all(not source_step(state, root, True) for root in range(5))
        assert all(tuple(sum(WEIGHTS[bit][axis] for bit in range(32) if mask >> bit & 1)
                         for axis in range(5)) == (7, 1, 1, 1, 1) for mask in state)
        maximum = max(map(abs, vector))
        width = 2 if maximum <= 32767 else 4
        path = OUT / f"level21_30001_highest_weight_kernel_{copy}.i{8*width}le"
        fmt = "<h" if width == 2 else "<i"
        path.write_bytes(b"".join(struct.pack(fmt, value) for value in vector))
        outputs.append({"copy": copy, "path": str(path.relative_to(ROOT)),
                        "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
                        "support": sum(bool(value) for value in vector),
                        "max_abs": maximum, "coefficient_width_bytes": width})
    report = {
        "schema": "p06-psi-q2-theta21-30001-kernels-v1",
        "exterior_degree": 21, "dynkin_label": "30001",
        "source_columns": len(source), "raising_rows": len(rows),
        "raising_nonzeros": sum(map(len, rows)), "prime": PRIME,
        "rank": len(pivots), "nullity": len(vectors),
        "free_columns": free, "maximum_pivot_width": max_width,
        "one_coefficient_mutation": {"column": mutant_column,
                                      "nonzero_raising_rows": mutation_failures},
        "independent_sparse_step_raising_checks": 10,
        "outputs": outputs,
        "seconds": {"build": built - started, "echelon": reduced - built,
                    "verify": time.time() - reduced},
        "passed": True,
        "scope": "Two exact highest seeds with full integer raising verification. No q2 Clebsch map, source membership, or Fhat image.",
    }
    RECEIPT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": True, "rank": len(pivots),
                      "nullity": len(vectors), "outputs": outputs}), flush=True)


if __name__ == "__main__":
    main()
