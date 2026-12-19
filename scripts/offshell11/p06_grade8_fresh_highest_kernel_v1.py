#!/usr/bin/env python3
"""Exact sparse B5 highest kernel for a missing grade-eight primitive type."""

import argparse
import hashlib
import json
import struct
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
from generate_level18_direct_kernels import (PRIME, RAISE, ROOTS, half_groups,
                                               highest, primitive_integer_nullspace,
                                               sparse_echelon, weight_basis)

P06 = ROOT / "docs/11d-offshell-work/P06"


def rows_for(degree, label):
    left, right = half_groups(0), half_groups(16)
    target = highest(label)
    source = weight_basis(degree, target, left, right)
    blocks = []
    row_count = 0
    for root in range(5):
        weight = tuple(target[a]+ROOTS[root][a] for a in range(5))
        basis = weight_basis(degree, weight, left, right)
        blocks.append({mask: index+row_count for index, mask in enumerate(basis)})
        row_count += len(basis)
    rows = [{} for _ in range(row_count)]
    for column, mask in enumerate(source):
        for root in range(5):
            for lower in range(32):
                upper = RAISE[root][lower]
                if upper < 0 or not(mask & (1 << lower)) or mask & (1 << upper):
                    continue
                output = (mask ^ (1 << lower)) | (1 << upper)
                low, high = sorted((lower, upper))
                interval = 0 if high == low+1 else ((1 << high)-1)^((1 << (low+1))-1)
                sign = -1 if (mask & interval).bit_count() & 1 else 1
                rows[blocks[root][output]][column] = sign
    return source, rows


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("degree", type=int)
    parser.add_argument("label")
    parser.add_argument("expected_nullity", type=int)
    args = parser.parse_args()
    assert (args.degree, args.label, args.expected_nullity) in {
        (20, "40010", 1), (18, "40100", 2),
        (18, "30010", 3), (16, "30100", 2), (10, "00100", 1)}
    out = P06 / (f"actual-image-curvature-fourform-grade8-theta{args.degree}-"
                 f"{args.label}-fresh-highest-kernel-v1.json")
    assert not out.exists()
    started = time.time()
    source, rows = rows_for(args.degree, args.label)
    built = time.time()
    pivots, width = sparse_echelon(rows, len(source), PRIME)
    reduced = time.time()
    assert len(source)-len(pivots) == args.expected_nullity
    free, vectors = primitive_integer_nullspace(rows, len(source), pivots, PRIME)
    verified = time.time()
    assert len(vectors) == args.expected_nullity
    entries = []
    for copy, vector in enumerate(vectors, 1):
        state = {mask: value for mask, value in zip(source, vector) if value}
        assert state and all(mask.bit_count() == args.degree for mask in state)
        path = P06 / (f"actual-image-curvature-fourform-grade8-theta{args.degree}-"
                      f"{args.label}-fresh-copy{copy}-highest-v1.bin")
        assert not path.exists()
        path.write_bytes(b"P06G08H1" + struct.pack("<I", len(state)) +
                         b"".join(struct.pack("<Iq", mask, value)
                                  for mask, value in sorted(state.items())))
        entries.append({"copy": copy, "support": len(state),
                        "max_abs": max(map(abs, state.values())),
                        "payload": str(path.relative_to(ROOT)),
                        "payload_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
                        "payload_bytes": path.stat().st_size,
                        "first_cell": list(min(state.items()))})
    report = {"schema": "p06-grade8-fresh-highest-kernel-v1", "passed": True,
              "theta": args.degree, "irrep": args.label,
              "highest_weight": list(highest(args.label)),
              "source_columns": len(source), "raising_rows": len(rows),
              "raising_nonzero_entries": sum(map(len, rows)),
              "exact_rank": len(pivots), "exact_nullity": len(vectors),
              "modular_prime": PRIME, "free_columns": free,
              "maximum_pivot_width": width,
              "entries": entries,
              "wall_seconds": {"matrix": built-started, "echelon": reduced-built,
                               "exact_reconstruct_verify": verified-reduced,
                               "total": verified-started},
              "scope": "Exact highest kernel via modular rank lower bound, complete exact integer raising residuals and rank-nullity upper bound. No D5 longitudinal descent, physical field pairing, cyclic payload, C/Fhat or selector claim."}
    out.write_text(json.dumps(report, indent=2, sort_keys=True)+"\n")
    print(hashlib.sha256(out.read_bytes()).hexdigest(), report["wall_seconds"]["total"])


if __name__ == "__main__":
    main()
