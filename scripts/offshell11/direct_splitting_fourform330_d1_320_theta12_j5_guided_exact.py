#!/usr/bin/env python3
"""Exact rational joint gate for two j3 scalars on 17 guided j5 rows."""

from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

from direct_splitting_fourform330_d1_320_theta12_j0123_joint import insert, separator

BASE = Path("results/direct_splitting_fourform330_d1_20261031")


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def q(value):
    return Fraction(*value)


def pq(value):
    return [value.numerator, value.denominator]


def main():
    bindings = {}

    def read(name):
        path = BASE / name
        bindings[name] = digest(path)
        return json.loads(path.read_text())

    old = read("theta12_necessary_j012_rank.json")
    rel = read("theta10_j0123_lift_relation_basis.json")
    joint = read("theta12_j0123_42term_joint_36_84p_84n_126.json")
    guided = read("theta12_j5_guided_p3_v1.json")
    mod = read("theta12_j5_guided_coupled_mod_p3_v1.json")
    target_count = len(guided["target_masks"])
    assert target_count == 17
    labels = [tuple(label) for label in joint["source_labels"]]
    source_labels = [tuple(label) for label in rel["source_labels"]]
    old_index = {tuple(label): i for i, label in enumerate(old["source_labels"])}
    assert len(labels) == 249 and len(source_labels) == 650
    j3_return = {}
    j4_return = {}
    j4_momentum = {}
    branches = ("36", "84p", "84n", "126")
    for k in (3, 4):
        for branch in branches:
            for typ in ("16", "128"):
                j3_return[k, branch, typ] = read(
                    f"theta12_adjoint_k{k}_{branch}_j3_{typ}.json")
    for k in (4, 5):
        for branch in branches:
            for typ in ("16", "128"):
                j4_return[k, branch, typ] = read(
                    f"theta12_adjoint_k{k}_{branch}_j4_{typ}.json")
                if k == 4:
                    j4_momentum[branch, typ] = read(
                        f"theta10_momentum_pullback_k4_{branch}_j4_{typ}.json")
    columns = []
    for label in labels:
        k, _, branch, copy = label
        if k <= 3:
            column = [q(row[old_index[label]]) for row in old["matrix_rows"]]
        else:
            column = [Fraction(0)] * 160
        for typ, count in (("16", 48), ("128", 68)):
            if k < 3:
                column.extend([Fraction(0)] * (2 * count))
            else:
                values = j3_return[k, branch, typ]["projected_d0_values_rational_pairs"][copy]
                assert len(values) == count
                column.extend(q(value) for pair in values for value in pair)
        assert len(column) == 392
        if k == 4:
            for typ, count in (("16", 72), ("128", 106)):
                values = j4_return[4, branch, typ]["projected_d0_values_rational_pairs"][copy]
                assert len(values) == count
                column.extend(q(value) for pair in values for value in pair)
        else:
            column.extend([Fraction(0)] * 356)
        assert len(column) == 748
        column.extend([Fraction(0)] * (2 * target_count))
        columns.append(column)
    assert len(columns) == 249
    for branch, count in (("36", 34), ("84p", 47), ("84n", 47), ("126", 55)):
        for copy in range(count):
            column = [Fraction(0)] * 392
            for typ, size in (("16", 72), ("128", 106)):
                values = j4_return[5, branch, typ]["projected_d0_values_rational_pairs"][copy]
                assert len(values) == size
                column.extend(q(value) for pair in values for value in pair)
            assert len(column) == 748
            if branch == "84n":
                values = guided["k5_correction_84n_rational_pairs"][copy]
                assert len(values) == target_count
                column.extend(q(value) for pair in values for value in pair)
            else:
                column.extend([Fraction(0)] * (2 * target_count))
            columns.append(column)
    assert len(columns) == 432 and all(len(column) == 748 + 2 * target_count
                                       for column in columns)
    defects = []
    for witness, relation_index in enumerate((10, 11)):
        relation = {index: q(value) for index, value in rel["fifty_joint_relations"][relation_index]}
        leading = defaultdict(Fraction)
        for index, weight in relation.items():
            if index < 249:
                continue
            for source, value in rel["p0_kernel_vectors"][index - 249]:
                leading[source] += weight * q(value)
        defect = [Fraction(0)] * 392 + [Fraction(0)] * 356
        for source, weight in leading.items():
            k, _, branch, copy = source_labels[source]
            if k != 4 or not weight:
                continue
            for typ, offset, count in (("16", 0, 72), ("128", 72, 106)):
                values = j4_momentum[branch, typ]["projected_momentum_values_rational_pairs"][copy]
                assert len(values) == count
                for row, pair in enumerate(values):
                    defect[392 + 2 * (offset + row)] += weight * q(pair[0])
                    defect[392 + 2 * (offset + row) + 1] += weight * q(pair[1])
        for index, weight in relation.items():
            if index < 249 and weight:
                for row, value in enumerate(columns[index][392:748], 392):
                    if value:
                        defect[row] += weight * value
        defect.extend(q(value) for pair in guided["leading_momentum_rational_pairs"][witness]
                      for value in pair)
        assert len(defect) == 748 + 2 * target_count
        defects.append(defect)
    lower_basis = []
    for index, column in enumerate(columns):
        insert(lower_basis, column[:748], {index: Fraction(1)})
    assert len(lower_basis) == mod["lower_correction_rank"] == 348
    for defect in defects:
        assert separator(lower_basis, defect[:748], [column[:748] for column in columns]) is None
    basis = []
    for index, column in enumerate(columns):
        insert(basis, column, {index: Fraction(1)})
    correction_rank = len(basis)
    assert correction_rank == mod["coupled_correction_rank"] == 356
    duals = []
    augmented = []
    for index, defect in enumerate(defects):
        candidate = separator(basis, defect, columns + augmented)
        independent, _ = insert(basis, defect, {432 + index: Fraction(1)})
        if independent:
            assert candidate is not None
            duals.append(candidate[1])
            augmented.append(defect)
    assert len(basis) == mod["coupled_augmented_with_two_j3_witnesses_rank"] == 358
    assert len(duals) == 2
    pairings = [[sum(value * defect[row] for row, value in dual.items())
                 for defect in defects] for dual in duals]
    det = pairings[0][0] * pairings[1][1] - pairings[0][1] * pairings[1][0]
    assert det
    for dual in duals:
        assert all(sum(value * column[row] for row, value in dual.items()) == 0
                   for column in columns)
    report = {
        "schema": "direct-splitting-fourform330-theta12-j5-guided-exact-v1",
        "passed": True,
        "target_rows": 748 + 2 * target_count,
        "correction_columns": len(columns),
        "correction_rank": correction_rank,
        "augmented_with_two_j3_leading_rank": len(basis),
        "lower_correction_rank": len(lower_basis),
        "two_target_duals": [{"rows": [[row, pq(value)] for row, value in sorted(dual.items())],
                              "pairings": [pq(value) for value in response]}
                             for dual, response in zip(duals, pairings)],
        "dual_response_determinant": pq(det),
        "witness_relation_indices": [10, 11],
        "bindings": bindings,
        "boundary": "Exact necessary j0..4 plus 17 guided physical j5 rows. The two displayed j3-scalar leading symbols cannot first-lift under any k0..6 correction: k6 annihilation is pre-adjoint for these rows. This does not exclude other scalar-leading combinations or prove the complete j5 target quotient, C_sigma, Fhat or physical closure.",
    }
    out = BASE / "theta12_j5_guided_exact_v1.json"
    out.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(out), "sha256": digest(out),
                      "rank": correction_rank, "augmented": len(basis),
                      "dual_supports": [len(dual) for dual in duals],
                      "determinant": pq(det)}), flush=True)


if __name__ == "__main__":
    main()
