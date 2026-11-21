#!/usr/bin/env python3
"""Exact small-sample Cl32 hull rank from the certified psi144+ image matrix."""

import bisect
import hashlib
import json
import math
import struct
import sys
from collections import defaultdict
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
STREAM = BASE / "psi-transverse-144-stream-v1"
PBW = ROOT / "results/primitive_scalar_pbw_v2/device.json.bin"
PRIMES = (65521, 65519)
N = 65536
BRANCH = sys.argv[1] if len(sys.argv) > 1 else "C_plus"
assert BRANCH in ("C_plus", "C_minus")
input_paths = [
    PBW,
    STREAM / "full320-rank.json",
    STREAM / "full320-seal.json",
    BASE / "actual-two-constraint-rank120-image-screen.json",
]
pbw = PBW.read_bytes()
assert pbw[:8] == b"OMEGAPB1"
stats = struct.unpack_from("<8I3Q", pbw, 8)
assert stats[0] == stats[1] == stats[2] == 0
assert stats[3] == 222 and stats[4] == 5817 and stats[8] == 3140062
states = struct.unpack_from(f"<{N}I", pbw, 64)
inverse = {state: i for i, state in enumerate(states)}
assert len(inverse) == N


def key(state):
    weights = tuple(sum(1 if ((bit >> (4 - axis)) & 1) == 0 else -1
                        for bit in range(16) if (state >> bit) & 1)
                    for axis in range(5))
    return (state.bit_count(), *weights)


keys = [key(state) for state in states]
groups = {}
for i, label in enumerate(keys):
    if label not in groups:
        groups[label] = [i, 1]
    else:
        assert groups[label][0] + groups[label][1] == i
        groups[label][1] += 1
assert len(groups) == 5817 and max(size for _, size in groups.values()) == 222


def shifted(label, weight):
    return (label[0] + weight[0], *(label[i + 1] + weight[i + 1] for i in range(5)))


weight = (3, 3, 1, 1, 1, 1)
offset = [0]
for label in keys:
    offset.append(offset[-1] + groups.get(shifted(label, weight), (0, 0))[1])
assert offset[-1] == 1555174


def stream_image(name):
    path = STREAM / f"plus-{name}.bin"
    input_paths.append(path)
    blob = path.read_bytes()
    assert blob[:8] == b"P06GAV1\0" and struct.unpack_from("<I", blob, 8)[0] == offset[-1]
    n = struct.unpack_from("<I", blob, 16)[0]
    values = dict(struct.unpack_from("<Iq", blob, 20 + 12 * i) for i in range(n))
    assert len(values) == n
    return values


rank_receipt = json.loads(input_paths[1].read_text())
seal = json.loads(input_paths[2].read_text())
size = json.loads(input_paths[3].read_text())
assert rank_receipt["passed"] and seal["passed"] and size["source_rank_arithmetic"]["source_minus_kernel"] == 7864320
chosen = rank_receipt["results"]["plus"][BRANCH]
assert chosen["integer_source_scale"] == 2 and chosen["Fhat_nonzero"] == 8791
names = ("q0-10001", "q2-30001-1", "q2-30001-2", "q1-01001-1", "q2-01001")
values = {}
for name, factor in zip(names, chosen["integer_source_weights"]):
    for cell, coefficient in stream_image(name).items():
        values[cell] = values.get(cell, 0) + factor * coefficient
values = {cell: coefficient for cell, coefficient in values.items() if coefficient}
assert len(values) == 8791


def hodge_sign(state):
    bits = [bit for bit in range(16) if (state >> bit) & 1]
    return -1 if ((sum(bits) - len(bits) * (len(bits) - 1) // 2) & 1) else 1


def matrix_blocks(filled=False, transpose=False, mutation_key=None):
    blocks = defaultdict(dict)
    for cell, coefficient in values.items():
        row = bisect.bisect_right(offset, cell) - 1
        label = keys[row]
        target_label = shifted(label, weight)
        col = groups[target_label][0] + cell - offset[row]
        if mutation_key is not None and label == mutation_key:
            continue
        if filled:
            coefficient *= hodge_sign(states[row]) * hodge_sign(states[col])
            row, col = inverse[65535 ^ states[row]], inverse[65535 ^ states[col]]
        if transpose:
            row, col = col, row
        group_key = keys[row]
        blocks[group_key][row, col] = coefficient
    return blocks


def elimination(block, prime):
    rows = defaultdict(dict)
    for (row, col), coefficient in block.items():
        value = coefficient % prime
        if value:
            rows[row][col] = value
    basis = {}
    pivots = []
    for row_index in sorted(rows):
        current = dict(rows[row_index])
        while current:
            col = min(current)
            if col not in basis:
                inverse_pivot = pow(current[col], -1, prime)
                basis[col] = {index: value * inverse_pivot % prime for index, value in current.items()}
                pivots.append((row_index, col))
                break
            multiplier = current[col]
            for index, value in basis[col].items():
                new = (current.get(index, 0) - multiplier * value) % prime
                if new:
                    current[index] = new
                else:
                    current.pop(index, None)
    return pivots


def determinant(block, pivots, prime):
    rows = [row for row, _ in pivots]
    cols = [col for _, col in pivots]
    matrix = [[block.get((row, col), 0) % prime for col in cols] for row in rows]
    answer = 1
    for k in range(len(rows)):
        pivot = next((r for r in range(k, len(rows)) if matrix[r][k]), None)
        assert pivot is not None
        if pivot != k:
            matrix[k], matrix[pivot] = matrix[pivot], matrix[k]
            answer = -answer
        value = matrix[k][k]
        answer = answer * value % prime
        inv = pow(value, -1, prime)
        for r in range(k + 1, len(rows)):
            factor = matrix[r][k] * inv % prime
            for c in range(k, len(rows)):
                matrix[r][c] = (matrix[r][c] - factor * matrix[k][c]) % prime
    return answer % prime


results = {}
empty_blocks = matrix_blocks()
for frame, use_filled, transpose in (("empty_vacuum_rows", False, False),
                                     ("filled_vacuum_rows", True, False),
                                     ("empty_vacuum_columns", False, True)):
    blocks = empty_blocks if frame == "empty_vacuum_rows" else matrix_blocks(use_filled, transpose)
    frame_results = {}
    for prime in PRIMES:
        histogram = defaultdict(int)
        witnesses = []
        product = 1
        total = 0
        for label in sorted(blocks):
            pivots = elimination(blocks[label], prime)
            rank = len(pivots)
            if not rank:
                continue
            det = determinant(blocks[label], pivots, prime)
            assert det
            product = product * det % prime
            total += rank
            histogram[rank] += 1
            witnesses.append({"weight_key": label, "rank": rank, "pivot_row_col": pivots,
                              "minor_mod_prime": det})
        assert total == 120 and histogram == {1: 80, 4: 10} and product
        frame_results[str(prime)] = {"rank": total, "nonzero_blocks": len(witnesses),
                                     "rank_histogram": dict(histogram),
                                     "block_minor_product_mod_prime": product,
                                     "witnesses": witnesses}
    results[frame] = frame_results

# A synthetic block deletion tests whether the rank machinery detects loss
# of one complete independent multiplicity direction.
rank_one_label = next(tuple(item["weight_key"]) for item in results["empty_vacuum_rows"][str(PRIMES[0])]["witnesses"]
                      if item["rank"] == 1)
mutated = matrix_blocks(mutation_key=rank_one_label)
mutation_ranks = {}
for prime in PRIMES:
    rank = sum(len(elimination(block, prime)) for block in mutated.values())
    assert rank == 119
    mutation_ranks[str(prime)] = rank

report = {
    "schema": "p06-full320-morita-hull-single-psi144-sample-v1",
    "passed": True,
    "sample": f"{BRANCH} transverse Spin10 144+ highest, exact combined q0+q1+q2 source",
    "source_image_nonzero_matrix_cells": len(values),
    "source_image_weight": list(weight),
    "fock_matrix_dimension": N,
    "imported_image_rank_upper": 120,
    "rational_matrix_rank": 120,
    "cl32_stable_hull_blocks": 120,
    "cl32_stable_hull_graded_size": [3932160, 3932160],
    "two_fock_vacua": "Empty-occupation and filled-occupation frames are related by exact Hodge-complement signed permutation. Reassembling the same source entries in both frames gives the same rank; this is a convention check, not an independent source producer.",
    "transpose_crosscheck": "Column-oriented elimination of the same entries checks the row-oriented rank algorithm.",
    "modular_results": results,
    "mutation": {"zeroed_weight_block": rank_one_label, "rank_by_prime": mutation_ranks},
    "input_sha256": {str(path.relative_to(ROOT)): hashlib.sha256(path.read_bytes()).hexdigest() for path in input_paths},
    "scope": "At generic nonnull momentum, one certified old gravitino image vector generates the entire 120-block Cl32-stable carrier, conditional on the saved top-cyclic PBW identification of the scalar superfield with the left-regular Clifford module. This is a hull size, not auxiliary action or off-shell closure.",
}
target = BASE / ("actual-image-full320-morita-hull-sample.json" if BRANCH == "C_plus"
                 else "actual-image-full320-morita-hull-sample-minus.json")
target.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
print(hashlib.sha256(target.read_bytes()).hexdigest())
