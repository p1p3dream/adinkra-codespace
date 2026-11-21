#!/usr/bin/env python3
"""Modular joint j0..5 gate for two j3-scalar source witnesses and seven j5 rows."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import struct

BASE = Path("results/direct_splitting_fourform330_d1_20261031")
P = 65521


def read(name):
    path = BASE / name
    return json.loads(path.read_text()), sha256(path.read_bytes()).hexdigest()


def q(value):
    return Fraction(*value)


def mod(value):
    assert value.denominator % P
    return value.numerator * pow(value.denominator, -1, P) % P


def rank(columns):
    basis = {}
    pivots = []
    for source, column in enumerate(columns):
        work = {i: value % P for i, value in enumerate(column) if value % P}
        while work:
            pivot = min(work)
            if pivot not in basis:
                factor = pow(work[pivot], -1, P)
                basis[pivot] = {i: value * factor % P for i, value in work.items()}
                pivots.append((source, pivot))
                break
            factor = work[pivot]
            for i, value in basis[pivot].items():
                new = (work.get(i, 0) - factor * value) % P
                if new:
                    work[i] = new
                else:
                    work.pop(i, None)
    return len(basis), pivots


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--pivot-count", type=int, default=1)
    args = parser.parse_args()
    guided_name = ("theta12_j5_guided_seven_rows_v1.json" if args.pivot_count == 1
                   else f"theta12_j5_guided_p{args.pivot_count}_v1.json")
    guided, guided_hash = read(guided_name)
    target_count = len(guided["target_masks"])
    extra_rows = 2 * target_count
    rel, rel_hash = read("theta10_j0123_lift_relation_basis.json")
    joint, joint_hash = read("theta12_j0123_42term_joint_36_84p_84n_126.json")
    binary = BASE / "theta12_full_j4_mod_matrix.bin"
    raw = binary.read_bytes()
    assert raw[:8] == b"J4MOD001" and struct.unpack_from("<3I", raw, 8) == (P, 434, 748)
    labels = [tuple(x) for x in joint["source_labels"]]
    source_labels = [tuple(x) for x in rel["source_labels"]]
    assert len(labels) == 249 and len(source_labels) == 650
    branches = ("36", "84p", "84n", "126")
    j4_return = {}
    j4_momentum = {}
    bindings = {
        guided_name: guided_hash,
        "theta10_j0123_lift_relation_basis.json": rel_hash,
        "theta12_j0123_42term_joint_36_84p_84n_126.json": joint_hash,
        "theta12_full_j4_mod_matrix.bin": sha256(raw).hexdigest(),
    }
    for branch in branches:
        for typ in ("16", "128"):
            name = f"theta12_adjoint_k4_{branch}_j4_{typ}.json"
            j4_return[branch, typ], bindings[name] = read(name)
            name = f"theta12_adjoint_k5_{branch}_j4_{typ}.json"
            j4_return[branch + "_k5", typ], bindings[name] = read(name)
            name = f"theta10_momentum_pullback_k4_{branch}_j4_{typ}.json"
            j4_momentum[branch, typ], bindings[name] = read(name)
    correction = [list(struct.unpack_from("<748H", raw, 20 + 1496 * index))
                  for index in range(432)]
    assert len(correction) == 432
    # Binary k5 columns differ from their exact highest-source normalization by
    # one nonzero scalar per copy. Translate the seven new rows consistently.
    count = {"36": 34, "84p": 47, "84n": 47, "126": 55}
    branch_start = 249 + count["36"] + count["84p"]
    scale_samples = []
    for copy in range(47):
        index = branch_start + copy
        exact = []
        for typ in ("16", "128"):
            values = j4_return["84n_k5", typ]["projected_d0_values_rational_pairs"][copy]
            exact.extend(q(value) for pair in values for value in pair)
        assert len(exact) == 356
        binary_segment = correction[index][392:]
        first = next(i for i, value in enumerate(binary_segment) if value)
        scale = mod(exact[first]) * pow(binary_segment[first], -1, P) % P
        assert scale and all(mod(value) == scale * binary_segment[i] % P
                             for i, value in enumerate(exact))
        scale_samples.append(scale)
        new_rows = guided["k5_correction_84n_rational_pairs"][copy]
        correction[index].extend(mod(q(value)) * pow(scale, -1, P) % P
                                 for pair in new_rows for value in pair)
    for index, column in enumerate(correction):
        if len(column) == 748:
            column.extend([0] * extra_rows)
        assert len(column) == 748 + extra_rows
    rank0, _ = rank(correction)
    assert rank0 >= 348
    witness_columns = []
    for witness, relation_index in enumerate((10, 11)):
        relation = {index: q(value) for index, value in rel["fifty_joint_relations"][relation_index]}
        leading = {}
        for index, weight in relation.items():
            if index < 249:
                continue
            for source, value in rel["p0_kernel_vectors"][index - 249]:
                leading[source] = leading.get(source, Fraction(0)) + weight * q(value)
        j4 = [Fraction(0)] * 356
        for source, weight in leading.items():
            k, _, branch, copy = source_labels[source]
            if k != 4 or not weight:
                continue
            offset = 0
            for typ, count_rows in (("16", 72), ("128", 106)):
                values = j4_momentum[branch, typ]["projected_momentum_values_rational_pairs"][copy]
                assert len(values) == count_rows
                for row, pair in enumerate(values):
                    j4[2 * (offset + row)] += weight * q(pair[0])
                    j4[2 * (offset + row) + 1] += weight * q(pair[1])
                offset += count_rows
        for index, weight in relation.items():
            if index >= 249 or not weight:
                continue
            k, _, branch, copy = labels[index]
            if k != 4:
                continue
            offset = 0
            for typ, count_rows in (("16", 72), ("128", 106)):
                values = j4_return[branch, typ]["projected_d0_values_rational_pairs"][copy]
                assert len(values) == count_rows
                for row, pair in enumerate(values):
                    j4[2 * (offset + row)] += weight * q(pair[0])
                    j4[2 * (offset + row) + 1] += weight * q(pair[1])
                offset += count_rows
        guided_rows = guided["leading_momentum_rational_pairs"][witness]
        column = [0] * 392 + [mod(value) for value in j4] + [
            mod(q(value)) for pair in guided_rows for value in pair
        ]
        assert len(column) == 748 + extra_rows
        witness_columns.append(column)
    lower_augmented_rank, _ = rank([column[:748] for column in correction + witness_columns])
    assert lower_augmented_rank == 348
    augmented_rank, pivots = rank(correction + witness_columns)
    report = {
        "schema": ("direct-splitting-fourform330-theta12-j5-guided-coupled-mod-v1"
                   if args.pivot_count == 1 else
                   "direct-splitting-fourform330-theta12-j5-guided-expanded-coupled-mod-v1"),
        "passed": True,
        "prime": P,
        "correction_columns": 432,
        "target_real_rows": 748 + extra_rows,
        "lower_correction_rank": 348,
        "lower_augmented_rank": lower_augmented_rank,
        "coupled_correction_rank": rank0,
        "coupled_augmented_with_two_j3_witnesses_rank": augmented_rank,
        "witness_relation_indices": [10, 11],
        "k5_84n_normalization_scales_mod_p": scale_samples,
        "pivot_source_indices_after_augmentation": [i for i, _ in pivots if i >= 432],
        "bindings": bindings,
        "boundary": f"One-prime necessary gate on {target_count} physical j5 rows coupled to the complete exact lower j0..4 correction family. Rank increase over a known rational correction rank would certify a fixed-witness obstruction; rank equality is only triage. Other j5 target rows and higher corrections remain open.",
    }
    out = BASE / ("theta12_j5_guided_coupled_mod_v1.json" if args.pivot_count == 1
                  else f"theta12_j5_guided_coupled_mod_p{args.pivot_count}_v1.json")
    out.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(out), "sha256": sha256(out.read_bytes()).hexdigest(),
                      "rank": rank0, "augmented": augmented_rank,
                      "lower_augmented": lower_augmented_rank}), flush=True)


if __name__ == "__main__":
    main()
