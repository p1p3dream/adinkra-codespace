#!/usr/bin/env python3
"""Exact theta21 highest kernels for the q2 gauge-inert psi channels."""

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

DATA = ROOT / "data/eleven_dimensional_spinor_bridge"
DOC = ROOT / "docs/11d-offshell-work/P06"
EXPECTED = {"01001": 1, "11001": 2}


def raising_system(label, left, right):
    target = highest(label)
    source = weight_basis(21, target, left, right)
    offsets = []
    row_count = 0
    for root in range(5):
        raised = tuple(target[i] + ROOTS[root][i] for i in range(5))
        basis = weight_basis(21, raised, left, right)
        offsets.append({mask: row_count + i for i, mask in enumerate(basis)})
        row_count += len(basis)
    rows = [{} for _ in range(row_count)]
    for column, mask in enumerate(source):
        for root in range(5):
            for lower in range(32):
                upper = RAISE[root][lower]
                if upper < 0 or not (mask >> lower & 1) or mask >> upper & 1:
                    continue
                output = (mask ^ (1 << lower)) | (1 << upper)
                low, high = sorted((lower, upper))
                interval = 0 if high == low + 1 else ((1 << high) - 1) ^ ((1 << (low + 1)) - 1)
                rows[offsets[root][output]][column] = -1 if (mask & interval).bit_count() & 1 else 1
    return target, source, rows


def main(label):
    assert label in EXPECTED
    start = time.time()
    left, right = half_groups(0), half_groups(16)
    target, masks, rows = raising_system(label, left, right)
    built = time.time()
    print(label, "columns", len(masks), "raising rows", len(rows), "nonzeros", sum(map(len, rows)), flush=True)
    pivots, width = sparse_echelon(rows, len(masks), PRIME)
    reduced = time.time()
    print(label, "rank", len(pivots), "nullity", len(masks) - len(pivots), "max width", width, flush=True)
    assert len(masks) - len(pivots) == EXPECTED[label]
    free, vectors = primitive_integer_nullspace(rows, len(masks), pivots, PRIME)
    assert len(vectors) == EXPECTED[label]
    output = []
    for copy, vector in enumerate(vectors, 1):
        state = {mask: value for mask, value in zip(masks, vector) if value}
        assert state and all(not source_step(state, root, True) for root in range(5))
        assert all(mask.bit_count() == 21 and tuple(sum(WEIGHTS[bit][axis]
                   for bit in range(32) if mask >> bit & 1) for axis in range(5)) == target
                   for mask in state)
        max_abs = max(map(abs, state.values()))
        width_bytes = 2 if max_abs < (1 << 15) else 4 if max_abs < (1 << 31) else 8
        fmt = {2: "h", 4: "i", 8: "q"}[width_bytes]
        payload = struct.pack(f"<{len(vector)}{fmt}", *vector)
        path = DATA / f"level21_{label}_highest_weight_kernel_{copy}.i{width_bytes*8}le"
        path.write_bytes(payload)
        output.append({"copy": copy, "path": str(path.relative_to(ROOT)),
                       "sha256": hashlib.sha256(payload).hexdigest(),
                       "support": len(state), "max_abs": max_abs,
                       "coefficient_width_bytes": width_bytes})
    mutant = next(i for i, value in enumerate(vectors[0]) if value)
    assert any(row.get(mutant, 0) for row in rows)
    receipt = {
        "schema": "p06-psi-q2-theta21-inert-kernels-v1", "passed": True,
        "dynkin_label": label, "exterior_degree": 21,
        "source_columns": len(masks), "raising_rows": len(rows),
        "raising_nonzeros": sum(map(len, rows)), "prime": PRIME,
        "rank": len(pivots), "nullity": len(vectors),
        "free_columns": free, "maximum_pivot_width": width,
        "one_coefficient_mutation_column": mutant,
        "independent_raising_checks": 5 * len(vectors), "outputs": output,
        "seconds": {"build": built-start, "echelon": reduced-built, "verify": time.time()-reduced},
        "scope": "Exact theta21 highest seeds. No q2 Clebsch, source membership, or curvature conclusion.",
    }
    destination = DOC / f"actual-image-psi-q2-theta21-{label}-kernels.json"
    destination.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print("receipt", destination, hashlib.sha256(destination.read_bytes()).hexdigest(), flush=True)


if __name__ == "__main__":
    assert len(sys.argv) == 2
    main(sys.argv[1])
