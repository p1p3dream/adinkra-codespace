#!/usr/bin/env python3
"""Necessary full j0..5 first-lift screen over one finite field.

This is a modular preflight, not a characteristic-zero lift verdict.
"""

from collections import defaultdict
from hashlib import sha256
import json
from pathlib import Path
import struct

import numpy as np


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
PRIME = 65521
J4_REAL = 748
J5_REAL = 452
SCALAR_REAL = 4
BRANCHES = (("36", "36", 34, 24), ("84", "84p", 51, 34),
            ("84", "84n", 51, 34), ("126", "126", 65, 38))


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def qmod(value):
    numerator, denominator = value
    assert denominator % PRIME
    return numerator * pow(denominator, -1, PRIME) % PRIME


def flatten(values):
    return [qmod(value) for pair in values for value in pair]


def rank(columns, rows):
    basis = {}
    pivot_columns = []
    for column, source in enumerate(columns):
        work = np.array(source[:rows], dtype=np.int64)
        for pivot in sorted(basis):
            factor = int(work[pivot])
            if factor:
                work[pivot:] = (work[pivot:] - factor * basis[pivot][pivot:]) % PRIME
        nonzero = np.flatnonzero(work)
        if len(nonzero):
            pivot = int(nonzero[0])
            work[pivot:] = work[pivot:] * pow(int(work[pivot]), -1, PRIME) % PRIME
            basis[pivot] = work
            pivot_columns.append(column)
    return len(basis), pivot_columns, sorted(basis)


def main():
    bindings = {}

    def read(name):
        path = BASE / name
        bindings[name] = digest(path)
        data = json.loads(path.read_text())
        assert data["passed"], name
        return data

    rel = read("theta10_j0123_lift_relation_basis.json")
    low = read("theta12_j0123_42term_joint_36_84p_84n_126.json")
    assert len(rel["fifty_joint_relations"]) == 50
    assert len(rel["source_labels"]) == 650
    correction_labels = [tuple(item) for item in low["source_labels"]]
    assert len(correction_labels) == 249
    assert correction_labels == [tuple(item) for item in rel["correction_labels"]]
    source_labels = [tuple(item) for item in rel["source_labels"]]

    j4_path = BASE / "theta12_full_j4_mod_matrix.bin"
    bindings[j4_path.name] = digest(j4_path)
    raw = j4_path.read_bytes()
    assert raw[:8] == b"J4MOD001"
    assert struct.unpack_from("<3I", raw, 8) == (PRIME, 434, J4_REAL)
    assert len(raw) == 20 + 434 * 2 * J4_REAL
    correction = [list(struct.unpack_from(f"<{J4_REAL}H", raw,
                                          20 + column * 2 * J4_REAL))
                  for column in range(432)]

    j4_source = {}
    j4_correction = {}
    j5_source = {}
    j5_correction = {}
    scalar = {}
    for typ, branch, k6_count, k5_count in BRANCHES:
        for target in ("16", "128"):
            j4_source[branch, target] = read(
                f"theta10_momentum_pullback_k4_{branch}_j4_{target}.json"
            )["projected_momentum_values_rational_pairs"]
            j4_correction[4, branch, target] = read(
                f"theta12_adjoint_k4_{branch}_j4_{target}.json"
            )["projected_d0_values_rational_pairs"]
            j4_correction[5, branch, target] = read(
                f"theta12_adjoint_k5_{branch}_j4_{target}.json"
            )["projected_d0_values_rational_pairs"]
            j5_source[branch, target] = read(
                f"theta10_momentum_pullback_k5_{branch}_j5_{target}.json"
            )["projected_momentum_values_rational_pairs"]
            j5_correction[5, branch, target] = read(
                f"theta12_adjoint_k5_{branch}_j5_{target}.json"
            )["projected_d0_values_rational_pairs"]
            j5_correction[6, branch, target] = read(
                f"theta12_adjoint_k6_{branch}_j5_{target}.json"
            )["projected_d0_values_rational_pairs"]
            assert len(j5_correction[5, branch, target]) == {
                "36": 34, "84p": 47, "84n": 47, "126": 55
            }[branch]
            assert len(j5_correction[6, branch, target]) == k6_count
            assert len(j5_source[branch, target]) == k5_count
        for k in (3, 4, 5):
            scalar[k, branch] = read(
                f"theta10_scalar_all_j3_k{k}_{branch}.json"
            )["scalar_coordinate_values_rational_pairs"]

    def j5_values(k, branch, copy):
        result = []
        for target, count in (("16", 96), ("128", 130)):
            values = j5_correction[k, branch, target][copy]
            assert len(values) == count
            result.extend(flatten(values))
        assert len(result) == J5_REAL
        return result

    for label in correction_labels:
        assert label[0] <= 4
    cursor = 249
    for typ, branch, _, _ in BRANCHES:
        count = {"36": 34, "84p": 47, "84n": 47, "126": 55}[branch]
        for copy in range(count):
            exact_j4 = [0] * 392
            for target, count_target in (("16", 72), ("128", 106)):
                values = j4_correction[5, branch, target][copy]
                assert len(values) == count_target
                exact_j4.extend(flatten(values))
            assert len(exact_j4) == J4_REAL
            correction[cursor + copy] = exact_j4 + j5_values(5, branch, copy)
        cursor += count
    assert cursor == 432
    assert all(len(column) == J4_REAL + J5_REAL for column in correction[249:])
    for column in correction[:249]:
        column.extend([0] * J5_REAL)
    for typ, branch, count, _ in BRANCHES:
        for copy in range(count):
            correction.append([0] * J4_REAL + j5_values(6, branch, copy))
    assert len(correction) == 633

    residual = []
    scalar_columns = []
    for relation in rel["fifty_joint_relations"]:
        j4 = [0] * 356
        j5 = [0] * J5_REAL
        s = [0] * SCALAR_REAL
        for index, value in relation:
            weight = qmod(value)
            if index < 249:
                k, typ, branch, copy = correction_labels[index]
                if k != 4:
                    continue
                for target, offset, count in (("16", 0, 72), ("128", 72, 106)):
                    values = j4_correction[4, branch, target][copy]
                    assert len(values) == count
                    for row, term in enumerate(flatten(values)):
                        j4[2 * offset + row] = (j4[2 * offset + row] + weight * term) % PRIME
                continue
            for source, kernel_value in rel["p0_kernel_vectors"][index - 249]:
                source_weight = weight * qmod(kernel_value) % PRIME
                k, typ, branch, copy = source_labels[source]
                if k == 4:
                    for target, offset, count in (("16", 0, 72), ("128", 72, 106)):
                        values = j4_source[branch, target][copy]
                        assert len(values) == count
                        for row, term in enumerate(flatten(values)):
                            j4[2 * offset + row] = (j4[2 * offset + row] +
                                                    source_weight * term) % PRIME
                if k == 5:
                    for target, offset, count in (("16", 0, 96), ("128", 96, 130)):
                        values = j5_source[branch, target][copy]
                        assert len(values) == count
                        for row, term in enumerate(flatten(values)):
                            j5[2 * offset + row] = (j5[2 * offset + row] +
                                                    source_weight * term) % PRIME
                if k in (3, 4, 5):
                    values = scalar[k, branch][copy]
                    assert len(values) == 2
                    for row, term in enumerate(flatten(values)):
                        s[row] = (s[row] + source_weight * term) % PRIME
        residual.append([0] * 392 + j4 + j5)
        scalar_columns.append(s)
    assert len(residual) == len(scalar_columns) == 50
    assert all(len(column) == J4_REAL + J5_REAL for column in residual)
    augmented = [column + [0] * SCALAR_REAL for column in correction]
    augmented += [column + s for column, s in zip(residual, scalar_columns)]
    correction_rank, correction_pivots, correction_rows = rank(correction, J4_REAL + J5_REAL)
    output_rank, output_pivots, output_rows = rank(correction + residual, J4_REAL + J5_REAL)
    scalar_rank, scalar_pivots, scalar_rows = rank(augmented, J4_REAL + J5_REAL + SCALAR_REAL)
    report = {
        "schema": "direct-splitting-fourform330-theta12-full-j5-mod-gate-v3",
        "passed": True,
        "prime": PRIME,
        "correction_columns": 633,
        "lower_compatible_source_columns": 50,
        "target_real_rows": J4_REAL + J5_REAL,
        "j3_scalar_real_rows": SCALAR_REAL,
        "correction_rank_mod_prime": correction_rank,
        "correction_plus_source_rank_mod_prime": output_rank,
        "correction_plus_source_plus_scalar_rank_mod_prime": scalar_rank,
        "modular_necessary_liftable_dimension": 50 - (output_rank - correction_rank),
        "modular_scalar_rank_on_necessary_kernel": scalar_rank - output_rank,
        "pivot_columns": {
            "correction": correction_pivots,
            "output": output_pivots,
            "scalar_augmented": scalar_pivots,
        },
        "pivot_target_rows": {
            "correction": correction_rows,
            "output": output_rows,
            "scalar_augmented": scalar_rows,
        },
        "bindings": bindings,
        "boundary": "One-prime modular necessary j0..5 invariant-target preflight. No characteristic-zero rank, physical original-transport all-sector audit, complete theta11 spill, C_sigma, Fhat or full lift claim.",
    }
    out = BASE / "theta12_full_j5_mod_gate_v3.json"
    out.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(out.relative_to(ROOT)),
                      "sha256": digest(out), "ranks": [correction_rank,
                      output_rank, scalar_rank]}))


if __name__ == "__main__":
    main()
