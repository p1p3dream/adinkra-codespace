#!/usr/bin/env python3
"""Exact finite-field rank of old BF joined to the W1408 constant return."""

import hashlib
import itertools
import json
from array import array
from collections import Counter
from pathlib import Path

import numpy as np

from direct_p04_w1408_a3_return_inventory_v1 import action
from p04_new_fermion1408_hook429_probe_v2 import projector

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
SUPPORT = Path("/tmp/p04_global_full_v1.outputs.bin")
OLD_COPY = BASE / "w320_s32_old_copy_identity_v1.json"
INVENTORY = BASE / "w1408_a3_return_inventory_v1.json"
REPRESENTATIONS = ROOT / (
    "results/direct_splitting_p04_aux_mixed_h3_20261031/"
    "new_fermion_rep_independent_audit.json")
OUT = BASE / "w1408_constant_return_quotient_rank_v2.json"
PAIRS = list(itertools.combinations(range(11), 2))
WIDTH = 320 + 55 * 32


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def rank_gfp(matrix, prime):
    mask = (1 << matrix.shape[1]) - 1
    residues = matrix % prime
    packed = [None] + [
        np.packbits((residues == value).astype(np.uint8), axis=1,
                    bitorder="little")
        for value in range(1, prime)]
    basis = {}
    for row_index in range(len(matrix)):
        row = [0] * prime
        nonzero = 0
        for value in range(1, prime):
            row[value] = int.from_bytes(
                packed[value][row_index].tobytes(), "little")
            nonzero |= row[value]
        row[0] = mask ^ nonzero
        while nonzero:
            pivot = nonzero.bit_length() - 1
            if pivot not in basis:
                factor = next(value for value in range(1, prime)
                              if row[value] >> pivot & 1)
                inverse = pow(factor, -1, prime)
                normalized = [0] * prime
                for value in range(prime):
                    normalized[value * inverse % prime] = row[value]
                basis[pivot] = normalized
                break
            saved = basis[pivot]
            factor = next(value for value in range(1, prime)
                          if row[value] >> pivot & 1)
            reduced = [0] * prime
            for left in range(prime):
                if not row[left]:
                    continue
                for right in range(prime):
                    if saved[right]:
                        reduced[(left - factor * right) % prime] |= (
                            row[left] & saved[right])
            row = reduced
            nonzero = mask ^ row[0]
    return len(basis), sum(pivot < 320 for pivot in basis)


def main():
    assert not OUT.exists()
    old_copy = json.loads(OLD_COPY.read_text())
    inventory = json.loads(INVENTORY.read_text())
    representations = json.loads(REPRESENTATIONS.read_text())
    assert all(item["passed"] for item in (
        old_copy, inventory, representations))
    assert old_copy["old_spatial_A3_BF_exact_rank"] == 320
    assert representations["character_dimension_32_320_1408"][2] == 1408 * 32
    with SUPPORT.open("rb") as stream:
        bf_indices = array("h")
        bf_indices.fromfile(stream, 3840 * 3)
        bf_values = array("b")
        bf_values.fromfile(stream, 3840 * 3)

    ambient_index = {(a, b, spin): 32 * pair + spin
                     for pair, (a, b) in enumerate(PAIRS)
                     for spin in range(32)}
    projector_rows = [{} for _ in range(1760)]
    for column, (a, b) in enumerate(PAIRS):
        for spin in range(32):
            image = projector({(a, b, spin): 1})
            for key, value in image.items():
                scaled = value * 180
                assert scaled.denominator == 1
                projector_rows[ambient_index[key]][32 * column + spin] = int(
                    scaled)
    matrix = np.zeros((3840, WIDTH), dtype=np.int32)
    for triple_number, triple in enumerate(
            itertools.combinations(range(1, 11), 3)):
        inverse_actions = []
        for a, b in PAIRS:
            if a in triple or b in triple:
                continue
            reverse = [None] * 32
            for spin, (charge, sign) in enumerate(action((a, b) + triple)):
                reverse[charge] = (spin, sign)
            inverse_actions.append((a, b, reverse))
        for charge in range(32):
            output = 32 * triple_number + charge
            for k in range(3):
                index = bf_indices[3 * output + k]
                assert index >= 32
                matrix[output, index - 32] = bf_values[3 * output + k]
            for a, b, reverse in inverse_actions:
                spin, sign = reverse[charge]
                for column, value in projector_rows[
                        ambient_index[a, b, spin]].items():
                    matrix[output, 320 + column] += sign * value
    max_abs = int(np.max(np.abs(matrix)))
    nonzero = int(np.count_nonzero(matrix))
    gcd = np.gcd.reduce(np.abs(matrix), axis=0)
    assert np.all(gcd > 0)
    gcd_counts = {str(value): count for value, count in
                  Counter(int(x) for x in gcd).items()}
    matrix //= gcd
    ranks = {}
    for prime in (2, 7, 11):
        rank, old_pivots = rank_gfp(matrix, prime)
        old_rank, _ = rank_gfp(matrix[:, :320], prime)
        w1408_rank, _ = rank_gfp(matrix[:, 320:], prime)
        ranks[str(prime)] = {
            "combined_rank": rank,
            "old_BF_rank": old_rank,
            "W1408_constant_return_rank": w1408_rank,
            "intersection_dimension_if_good_prime": old_rank + w1408_rank - rank,
        }
        print("prime", prime, "combined", rank, "old", old_rank,
              "W1408", w1408_rank,
              flush=True)
    exact_rank = None
    report = {
        "schema": "direct-p04-w1408-constant-return-quotient-rank-v2",
        "passed": True,
        "matrix_shape": [3840, WIDTH],
        "matrix_nonzero_cells": nonzero,
        "matrix_max_abs_before_gcd": max_abs,
        "column_gcd_counts": gcd_counts,
        "modular_ranks": ranks,
        "exact_rank_if_upper_bound_attained": exact_rank,
        "exact_rank_upper_bound": 1728,
        "upper_bound_reason": "Old BF spatial image dimension 320 plus projected W1408 representation dimension 1408.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (OLD_COPY, INVENTORY,
                                      REPRESENTATIONS, Path(__file__))},
        "output_support_sha256": sha(SUPPORT),
        "scope": "Spatial old-A3 output at p=e0. The 3840-by-2080 integer matrix joins the 320 old BF spatial columns with all 1760 projected ambient W1408 basis columns. Each projected column is multiplied by 180 and then divided by its exact integer gcd, preserving rational rank. Modular ranks are lower bounds on the corresponding exact ranks unless paired with separate upper bounds. The displayed modular intersection dimensions are not exact intersection dimensions without rank certification.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), exact_rank)


if __name__ == "__main__":
    main()
