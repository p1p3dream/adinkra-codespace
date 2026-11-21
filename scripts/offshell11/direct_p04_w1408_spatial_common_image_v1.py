#!/usr/bin/env python3
"""Exact 1440-dimensional common spatial image for old and W1408 returns."""

import hashlib
import itertools
import json
from array import array
from fractions import Fraction
from pathlib import Path

import numpy as np

from direct_p04_w1408_a3_return_inventory_v1 import action
from direct_p04_w1408_constant_return_quotient_rank_v2 import rank_gfp
from p04_new_fermion1408_hook429_probe_v2 import ETA, projector

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
SUPPORT = Path("/tmp/p04_global_full_v1.outputs.bin")
QUOTIENT = BASE / "w1408_old_intersection_exact_v1.json"
PAIR_SCREEN = BASE / "w1408_nonold_joint_source_screen_v2.json"
OUT = BASE / "w1408_spatial_common_image_v1.json"
PAIRS = list(itertools.combinations(range(11), 2))
SPATIAL_PAIRS = list(itertools.combinations(range(1, 11), 2))
SPATIAL_PAIR_INDEX = {pair: index for index, pair in
                      enumerate(SPATIAL_PAIRS)}
AMBIENT_INDEX = {(a, b, spin): 32 * index + spin
                 for index, (a, b) in enumerate(PAIRS)
                 for spin in range(32)}
H_START = 0
OLD_START = 1440
CONSTANT_START = 1760
PAIR_START = 3520
WIDTH = 5280


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def insert_exact(basis, original):
    row = {index: Fraction(value) for index, value in original.items()
           if value}
    operations = 0
    while row:
        pivot = min(row)
        if pivot not in basis:
            divisor = row[pivot]
            basis[pivot] = {index: value / divisor
                            for index, value in row.items()}
            return pivot, operations, len(row)
        factor = row.pop(pivot)
        for index, value in basis[pivot].items():
            if index == pivot:
                continue
            updated = row.get(index, 0) - factor * value
            if updated:
                row[index] = updated
            else:
                row.pop(index, None)
        operations += 1
    return None, operations, 0


def main():
    assert not OUT.exists()
    quotient = json.loads(QUOTIENT.read_text())
    pair_screen = json.loads(PAIR_SCREEN.read_text())
    assert quotient["passed"] and pair_screen["passed"]
    assert quotient["combined_return_exact_rank"] == 1440
    with SUPPORT.open("rb") as stream:
        bf_indices = array("h")
        bf_indices.fromfile(stream, 3840 * 3)
        bf_values = array("b")
        bf_values.fromfile(stream, 3840 * 3)
    projector_rows = [{} for _ in range(1760)]
    for column, (a, b) in enumerate(PAIRS):
        for spin in range(32):
            image = projector({(a, b, spin): 1})
            for key, value in image.items():
                scaled = 180 * value
                assert scaled.denominator == 1
                projector_rows[AMBIENT_INDEX[key]][32 * column + spin] = int(
                    scaled)
    h_matrix = np.zeros((3840, 1440), dtype=np.int8)
    basis = {}
    operations = 0
    max_pivot_support = 0
    nonzero_input_cells = 0
    first_extra_pivot = None
    rows_checked = 0
    for triple_number, triple in enumerate(
            itertools.combinations(range(1, 11), 3)):
        outside = []
        for a, b in SPATIAL_PAIRS:
            if a in triple or b in triple:
                continue
            reverse = [None] * 32
            for spin, (charge, sign) in enumerate(action((a, b) + triple)):
                reverse[charge] = (spin, sign)
            outside.append((a, b, reverse))
        temporal = []
        for axis in range(1, 11):
            if axis in triple:
                continue
            reverse = [None] * 32
            for spin, (charge, sign) in enumerate(action((0, axis) + triple)):
                reverse[charge] = (spin, sign)
            temporal.append((0, axis, reverse))
        inside_pairs = []
        for a, b in itertools.combinations(triple, 2):
            remaining = next(axis for axis in triple if axis not in (a, b))
            parity = (-1) ** (
                triple.index(a) + triple.index(b) - 1)
            reverse = [None] * 32
            for spin, (charge, sign) in enumerate(action((0, remaining))):
                reverse[charge] = (spin, sign)
            inside_pairs.append((a, b, parity * ETA[a] * ETA[b], reverse))
        for charge in range(32):
            output = 32 * triple_number + charge
            row = {}
            for a, b, reverse in outside:
                spin, sign = reverse[charge]
                h_column = 32 * SPATIAL_PAIR_INDEX[a, b] + spin
                row[h_column] = sign
                h_matrix[output, h_column] = sign
                for column, value in projector_rows[
                        AMBIENT_INDEX[a, b, spin]].items():
                    key = CONSTANT_START + column
                    row[key] = row.get(key, 0) + sign * value
            for a, b, reverse in temporal:
                spin, sign = reverse[charge]
                for column, value in projector_rows[
                        AMBIENT_INDEX[a, b, spin]].items():
                    key = CONSTANT_START + column
                    row[key] = row.get(key, 0) + sign * value
            for k in range(3):
                index = bf_indices[3 * output + k]
                row[OLD_START + index - 32] = bf_values[
                    3 * output + k]
            for a, b, parity, reverse in inside_pairs:
                spin, sign = reverse[charge]
                for column, value in projector_rows[
                        AMBIENT_INDEX[a, b, spin]].items():
                    key = PAIR_START + column
                    row[key] = row.get(key, 0) + parity * sign * value
            row = {key: value for key, value in row.items() if value}
            nonzero_input_cells += len(row)
            pivot, count, support = insert_exact(basis, row)
            operations += count
            max_pivot_support = max(max_pivot_support, support)
            rows_checked += 1
            if pivot is not None and len(basis) > 1440:
                first_extra_pivot = {
                    "output": output, "triple": list(triple),
                    "charge": charge, "pivot": pivot,
                }
                break
            if rows_checked % 500 == 0:
                print("rows", rows_checked, "rank", len(basis),
                      "operations", operations, flush=True)
        if first_extra_pivot:
            break
    assert first_extra_pivot is None
    assert rows_checked == 3840
    assert len(basis) == 1440
    h_rank_mod_11, _ = rank_gfp(h_matrix, 11)
    assert h_rank_mod_11 == 1440
    # H has 1440 source columns and exact rank 1440. The exact joint
    # row rank 1440 proves B, R_const and R_pair all lie in its image.
    # The separate old+R_const rank is also exactly 1440, hence its
    # image equals H and contains R_pair.
    report = {
        "schema": "direct-p04-w1408-spatial-common-image-v1",
        "passed": True,
        "spatial_outputs": rows_checked,
        "joined_columns": WIDTH,
        "joined_nonzero_input_cells": nonzero_input_cells,
        "joined_exact_rational_rank": len(basis),
        "joined_exact_elimination_operations": operations,
        "max_new_pivot_row_support": max_pivot_support,
        "first_extra_pivot": first_extra_pivot,
        "H_spatial_twoform_spinor_columns": 1440,
        "H_rank_mod_11": h_rank_mod_11,
        "H_exact_rank": 1440,
        "old_plus_W1408_constant_exact_rank": quotient[
            "combined_return_exact_rank"],
        "pair_gamma_image_contained_in_old_plus_constant": True,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (QUOTIENT, PAIR_SCREEN,
                                      Path(__file__))},
        "output_support_sha256": sha(SUPPORT),
        "scope": "Exact spatial old-A3 target-image containment at p=e0. H is the raw spatial twoform-spinor constant-return map. Full exact sparse elimination of all 3840 target rows and all 5280 joined columns proves old BF, projected W1408 constant return and projected pair-gamma derivative return share H's 1440-dimensional image. No source-map, gauge or off-shell claim follows.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), len(basis), operations, max_pivot_support)


if __name__ == "__main__":
    main()
