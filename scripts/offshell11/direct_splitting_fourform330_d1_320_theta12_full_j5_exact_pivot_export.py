#!/usr/bin/env python3
"""Export exact rational target rows for full j0..5 first-lift duals."""

from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
BRANCHES = (("36", "36", 34, 24, 34), ("84", "84p", 51, 34, 47),
            ("84", "84n", 51, 34, 47), ("126", "126", 65, 38, 55))


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def q(value):
    return Fraction(*value)


def main():
    bindings = {}

    def read(name):
        path = BASE / name
        bindings[name] = digest(path)
        data = json.loads(path.read_text())
        assert data["passed"], name
        return data

    modular = read("theta12_full_j5_mod_gate_v3.json")
    rows = modular["pivot_target_rows"]["output"]
    cols = modular["pivot_columns"]["output"]
    assert len(rows) == len(cols) == 559
    assert rows == sorted(set(rows))
    assert len(set(cols)) == 559 and max(cols) < 683
    row_index = {row: index for index, row in enumerate(rows)}
    lower = read("theta12_necessary_j012_rank.json")
    old_index = {tuple(label): i for i, label in enumerate(lower["source_labels"])}
    joint = read("theta12_j0123_42term_joint_36_84p_84n_126.json")
    correction_labels = [tuple(label) for label in joint["source_labels"]]
    assert len(correction_labels) == 249
    relations = read("theta10_j0123_lift_relation_basis.json")
    assert correction_labels == [tuple(label) for label in relations["correction_labels"]]
    source_labels = [tuple(label) for label in relations["source_labels"]]
    assert len(source_labels) == 650 and len(relations["fifty_joint_relations"]) == 50

    d0 = {}
    momentum = {}
    scalar = {}
    for typ, branch, k6_count, k5_source_count, k5_correction_count in BRANCHES:
        for k, j in ((3, 3), (4, 3), (4, 4), (5, 4), (5, 5), (6, 5)):
            for target in ("16", "128"):
                d0[k, branch, j, target] = read(
                    f"theta12_adjoint_k{k}_{branch}_j{j}_{target}.json"
                )["projected_d0_values_rational_pairs"]
        for k, j in ((4, 4), (5, 5)):
            for target in ("16", "128"):
                momentum[k, branch, j, target] = read(
                    f"theta10_momentum_pullback_k{k}_{branch}_j{j}_{target}.json"
                )["projected_momentum_values_rational_pairs"]
        for k in (3, 4, 5):
            scalar[k, branch] = read(
                f"theta10_scalar_all_j3_k{k}_{branch}.json"
            )["scalar_coordinate_values_rational_pairs"]
        assert len(d0[5, branch, 5, "16"]) == k5_correction_count
        assert len(d0[6, branch, 5, "16"]) == k6_count
        assert len(momentum[5, branch, 5, "16"]) == k5_source_count

    columns = []

    def add_block(out, offset, values, weight=Fraction(1)):
        for coordinate, pair in enumerate(values):
            for component, value in enumerate(pair):
                row = offset + 2 * coordinate + component
                if row not in row_index:
                    continue
                new = out.get(row, Fraction(0)) + weight * q(value)
                if new:
                    out[row] = new
                else:
                    out.pop(row, None)

    def correction_column(k, branch, copy, label=None):
        out = {}
        if k <= 3:
            assert label is not None
            index = old_index[label]
            for row, entries in enumerate(lower["matrix_rows"]):
                if row in row_index:
                    value = q(entries[index])
                    if value:
                        out[row] = value
        if k in (3, 4):
            for target, offset, count in (("16", 160, 48), ("128", 256, 68)):
                values = d0[k, branch, 3, target][copy]
                assert len(values) == count
                add_block(out, offset, values)
        if k in (4, 5):
            for target, offset, count in (("16", 392, 72), ("128", 536, 106)):
                values = d0[k, branch, 4, target][copy]
                assert len(values) == count
                add_block(out, offset, values)
        if k in (5, 6):
            for target, offset, count in (("16", 748, 96), ("128", 940, 130)):
                values = d0[k, branch, 5, target][copy]
                assert len(values) == count
                add_block(out, offset, values)
        return out

    for label in correction_labels:
        k, typ, branch, copy = label
        columns.append(correction_column(k, branch, copy, label))
    for typ, branch, _, _, count in BRANCHES:
        for copy in range(count):
            columns.append(correction_column(5, branch, copy))
    assert len(columns) == 432
    for typ, branch, count, _, _ in BRANCHES:
        for copy in range(count):
            columns.append(correction_column(6, branch, copy))
    assert len(columns) == 633

    scalars = []
    for relation in relations["fifty_joint_relations"]:
        out = {}
        scalar_column = [Fraction(0) for _ in range(4)]
        for index, value in relation:
            weight = q(value)
            if index < 249:
                k, typ, branch, copy = correction_labels[index]
                if k == 4:
                    for target, offset, count in (("16", 392, 72), ("128", 536, 106)):
                        values = d0[4, branch, 4, target][copy]
                        assert len(values) == count
                        add_block(out, offset, values, weight)
                continue
            for source, kernel_value in relations["p0_kernel_vectors"][index - 249]:
                source_weight = weight * q(kernel_value)
                k, typ, branch, copy = source_labels[source]
                if k == 4:
                    for target, offset, count in (("16", 392, 72), ("128", 536, 106)):
                        values = momentum[4, branch, 4, target][copy]
                        assert len(values) == count
                        add_block(out, offset, values, source_weight)
                if k == 5:
                    for target, offset, count in (("16", 748, 96), ("128", 940, 130)):
                        values = momentum[5, branch, 5, target][copy]
                        assert len(values) == count
                        add_block(out, offset, values, source_weight)
                if k in (3, 4, 5):
                    values = scalar[k, branch][copy]
                    assert len(values) == 2
                    for coordinate, pair in enumerate(values):
                        scalar_column[2 * coordinate] += source_weight * q(pair[0])
                        scalar_column[2 * coordinate + 1] += source_weight * q(pair[1])
        columns.append(out)
        scalars.append(scalar_column)
    assert len(columns) == 683 and len(scalars) == 50
    assert all(not value[1] and not value[3] for value in scalars)

    lines = []
    for column, values in enumerate(columns):
        for row, value in sorted(values.items()):
            lines.append((row_index[row], column, value.numerator, value.denominator))
    output = BASE / "theta12_full_j5_exact_pivot_matrix_v3.tsv"
    with output.open("w") as stream:
        stream.write(f"{len(rows)} {len(columns)} {len(lines)}\n")
        for row, column, numerator, denominator in lines:
            stream.write(f"{row} {column} {numerator} {denominator}\n")
    rhs_path = BASE / "theta12_full_j5_exact_pivot_rhs_v3.tsv"
    pivot_set = set(cols)
    with rhs_path.open("w") as stream:
        stream.write(f"{len(columns)} {len(cols)} 2\n")
        for column in range(len(columns)):
            values = ([Fraction(0)] * 4 if column < 633
                      else scalars[column - 633])
            first, second = values[0], values[2]
            stream.write(f"{column} {int(column in pivot_set)} "
                         f"{first.numerator} {first.denominator} "
                         f"{second.numerator} {second.denominator}\n")
    report = {
        "schema": "direct-splitting-fourform330-theta12-full-j5-exact-pivot-export-v3",
        "passed": True,
        "target_rows": rows,
        "pivot_columns": cols,
        "exported_shape": [len(rows), len(columns)],
        "nonzero_entries": len(lines),
        "scalar_on_50": [
            [[value.numerator, value.denominator] for value in column]
            for column in scalars
        ],
        "matrix_sha256": digest(output),
        "rhs_sha256": digest(rhs_path),
        "bindings": bindings,
        "boundary": "Exact rational values on modular pivot target rows only. The dual solver must verify all 683 columns; no full characteristic-zero rank or first-lift claim is made by this export.",
    }
    path = BASE / "theta12_full_j5_exact_pivot_export_v3.json"
    path.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(path.relative_to(ROOT)),
                      "sha256": digest(path), "matrix_sha256": digest(output),
                      "rhs_sha256": digest(rhs_path),
                      "shape": report["exported_shape"], "nonzero": len(lines)}))


if __name__ == "__main__":
    main()
