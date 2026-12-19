#!/usr/bin/env python3
"""Exact bounded E3 field Clebsch and theta22 B5 highest seed for 40100."""
from __future__ import annotations

import hashlib
import itertools
import json
import math
import struct
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "scripts/offshell11"))
from generate_level18_direct_kernels import (PRIME, half_groups, highest,
    primitive_integer_nullspace, sparse_echelon, weight_basis)
from p06_grade18_hook_highest_seeds import coefficient
from p06_grade18_q4_20010_longitudinal_export import field_combine, field_pair, field_step, fifth
from p06_grade20_q3_20100_pbw_paths import independent
from p06_grade20_q3_20100_longitudinal_export import rank_kernel
from p06_psi_gamma_traceless_highest import source_step

BASE = ROOT / "docs/11d-offshell-work/P06"
RECEIPT = BASE / "actual-image-curvature-fourform-grade12-q5-theta22-40100-aux-field-seed.json"
SEED = BASE / "actual-image-curvature-fourform-grade12-q5-theta22-40100-aux-highest.bin"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def theta_highest():
    left, right = half_groups(0), half_groups(16)
    source = weight_basis(10, highest("40100"), left, right)
    rows = {}
    for col, mask in enumerate(source):
        for root in range(5):
            for target, value in source_step({mask: 1}, root, True).items():
                rows.setdefault((root, target), {})[col] = value
    matrix = list(rows.values())
    pivots, _ = sparse_echelon(matrix, len(source), PRIME)
    _, vectors = primitive_integer_nullspace(matrix, len(source), pivots, PRIME)
    assert len(vectors) == 1 and len(pivots) == len(source) - 1
    theta10 = {m: v for m, v in zip(source, vectors[0]) if v}
    assert all(not source_step(theta10, r, True) for r in range(5))
    target_basis = weight_basis(22, highest("40100"), left, right)
    theta22 = {m: value for m in target_basis if (value := coefficient(m, theta10, 6))}
    assert theta22 and all(not source_step(theta22, r, True) for r in range(5))
    divisor = math.gcd(*theta22.values())
    theta22 = {m: v // divisor for m, v in theta22.items()}
    return len(source), len(rows), len(pivots), theta10, theta22, divisor


def field_descendant():
    highest_field = {((0, 0, 0, 0), (0, 1, 2)): 1}
    assert all(not field_step(highest_field, r, True) for r in range(5))
    target = (4, 4, 4, 4, 4)
    states = {(0,) * 5: [((), highest_field)]}
    for depth in range(1, 21):
        for counts in itertools.product(*(range(x + 1) for x in target)):
            if sum(counts) != depth:
                continue
            pivots, accepted = {}, []
            for root in range(5):
                if not counts[root]:
                    continue
                prior = list(counts)
                prior[root] -= 1
                for path, state in states.get(tuple(prior), []):
                    lowered = field_step(state, root, False)
                    if lowered and independent(lowered, pivots):
                        accepted.append((path + (root,), lowered))
            if accepted:
                states[counts] = accepted
    final = states[target]
    images = [[field_step(state, root, True) for _, state in final] for root in range(4)]
    images.append([fifth(state, field_step) for _, state in final])
    pivots, rows = {}, []
    for block in images:
        for key in sorted(set().union(*(set(x) for x in block))):
            row = [state.get(key, 0) for state in block]
            if independent({i: x for i, x in enumerate(row) if x}, pivots):
                rows.append(row)
    rank, kernel = rank_kernel(rows, len(final))
    assert rank == len(final) - 1 and len(kernel) == 1
    den = math.lcm(*(x.denominator for x in kernel[0]))
    coefficients = [int(x * den) for x in kernel[0]]
    divisor = math.gcd(*coefficients)
    coefficients = [x // divisor for x in coefficients]
    field = field_combine([state for _, state in final], coefficients)
    assert field and all(not field_step(field, r, True) for r in range(4))
    assert not fifth(field, field_step)
    physical = ((5, 5, 5, 5), (0, 1, 2))
    coordinate = field.get(physical, 0)
    pairing, hits = field_pair(field, physical)
    assert coordinate and pairing
    return final, coefficients, rank, len(field), coordinate, str(pairing), hits


def main():
    basis, rows, rank, theta10, theta22, divisor = theta_highest()
    final, coefficients, field_rank, field_support, coordinate, pairing, hits = field_descendant()
    SEED.write_bytes(b"P06G12H1" + struct.pack("<I", len(theta22)) +
                     b"".join(struct.pack("<Iq", m, v) for m, v in sorted(theta22.items())))
    result = {"schema": "p06-grade12-q5-40100-aux-field-seed-v1", "passed": True,
              "source_domain": "H4(V) tensor Lambda3(V), followed by U circ i_p",
              "theta10_weight_columns": basis, "theta10_raising_rows": rows,
              "theta10_raising_rank": rank, "theta10_highest_support": len(theta10),
              "theta22_highest_support": len(theta22), "theta22_L6_divisor": divisor,
              "theta22_highest_payload": str(SEED.relative_to(ROOT)),
              "theta22_highest_sha256": sha(SEED), "field_D5_paths": [list(path) for path, _ in final],
              "field_D5_path_coefficients": coefficients, "field_D5_raising_rank": field_rank,
              "field_D5_support": field_support, "physical_coordinate": coordinate,
              "opposite_invariant_pairing": pairing, "pairing_hits": hits,
              "scope": "Exact B5 highest seed and nonzero correctly typed E3 field projection. Theta22 D5 target descendant, cyclic GPU payload, C_sigma, Fhat, and selector remain open."}
    RECEIPT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(RECEIPT), len(theta22), len(final), pairing)


if __name__ == "__main__":
    main()
