#!/usr/bin/env python3
"""Exact selected j6 quotient versus the full 42D j4 scalar map."""

from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def q(pair):
    return Fraction(*pair)


def rank(columns):
    basis = {}
    for source in columns:
        vector = list(source)
        for pivot in sorted(basis):
            factor = vector[pivot]
            if factor:
                vector = [x - factor * y for x, y in zip(vector, basis[pivot])]
        pivot = next((i for i, value in enumerate(vector) if value), None)
        if pivot is not None:
            head = vector[pivot]
            basis[pivot] = [value / head for value in vector]
    return len(basis)


def parse_weight_lines(path):
    lines = path.read_text().splitlines()[1:]
    result = {}
    for line in lines:
        parts = line.split()
        result[int(parts[0])] = {
            int(column): Fraction(value)
            for column, value in (item.split(":") for item in parts[1:])
        }
    return result


def main():
    paths = []

    def read(name):
        path = BASE / name
        paths.append(path)
        data = json.loads(path.read_text())
        assert data["passed"], name
        return data

    source_batches = [
        read(f"theta12_j6_all42_source_copy{start:02d}_08_v1.json")
        for start in range(0, 32, 8)
    ]
    correction_batches = [
        read(f"theta12_j6_all42_correction_copy{start:02d}_{min(8,51-start):02d}_v1.json")
        for start in range(0, 51, 8)
    ]
    masks = source_batches[0]["target_masks"]
    assert len(masks) == 16
    for batch in source_batches + correction_batches:
        assert batch["target_masks"] == masks
    source_response = [
        [q(value) for row in column for value in row]
        for batch in source_batches for column in batch["responses"]
    ]
    correction_response = [
        [q(value) for row in column for value in row]
        for batch in correction_batches for column in batch["responses"]
    ]
    assert len(source_response) == 32 and len(correction_response) == 51
    assert all(len(x) == 32 for x in source_response + correction_response)

    relations = read("theta10_j0123_lift_relation_basis.json")
    scalar = read("theta12_full_j5_exact_survivor_scalar_v1.json")
    guided = read("theta12_j6_j4scalar_guided_expanded_v1.json")
    null_guided = read("theta12_j6_j4scalar_nullspace_expanded_v1.json")
    source_kernel_path = BASE / "theta12_full_j5_exact_source_kernel_v3.tsv"
    correction_path = BASE / "theta12_full_j5_exact_source_kernel_v3.tsv.corrections"
    correction_null_path = BASE / "theta12_full_j5_exact_source_kernel_v3.tsv.correction_null"
    paths.extend((source_kernel_path, correction_path, correction_null_path))
    source_kernel = parse_weight_lines(source_kernel_path)
    source_correction = parse_weight_lines(correction_path)
    correction_null = parse_weight_lines(correction_null_path)
    assert len(source_kernel) == len(source_correction) == 42
    assert len(correction_null) == 82
    source_labels = [tuple(label) for label in relations["source_labels"]]
    source_columns = []
    for free in sorted(source_kernel):
        weights = defaultdict(Fraction)
        relation = defaultdict(Fraction)
        relation[free] = Fraction(1)
        for pivot, coefficient in source_kernel[free].items():
            relation[pivot] -= coefficient
        for relation_index, relation_weight in relation.items():
            for block_index, block_weight in relations["fifty_joint_relations"][relation_index]:
                if block_index < 249:
                    continue
                for source_index, source_weight in relations["p0_kernel_vectors"][block_index-249]:
                    k, typ, branch, copy = source_labels[source_index]
                    if k == 6 and (typ, branch) == ("84", "84n"):
                        weights[copy] += relation_weight * q(block_weight) * q(source_weight)
        out = [Fraction(0) for _ in range(32)]
        for copy, weight in weights.items():
            for coordinate, value in enumerate(source_response[copy]):
                out[coordinate] += weight * value
        for column, weight in source_correction[free].items():
            if 517 <= column <= 567:
                for coordinate, value in enumerate(correction_response[column-517]):
                    out[coordinate] += weight * value
        source_columns.append(out)
    null_columns = []
    null_labels = []
    for free, vector in correction_null.items():
        weights = {column-517: weight for column, weight in vector.items()
                   if 517 <= column <= 567}
        if not weights:
            continue
        null_labels.append(free)
        out = [Fraction(0) for _ in range(32)]
        for copy, weight in weights.items():
            for coordinate, value in enumerate(correction_response[copy]):
                out[coordinate] += weight * value
        null_columns.append(out)
    assert len(null_columns) == 8
    assert null_labels == null_guided["correction_null_active_labels"]
    for offset, free in enumerate(range(17, 22)):
        index = sorted(source_kernel).index(free)
        expected = [q(value) for row in guided["combined_values"][offset]
                    for value in row]
        assert source_columns[index] == expected
    for offset, column in enumerate(null_columns):
        expected = [q(value) for row in null_guided["null_values"][offset]
                    for value in row]
        assert column == expected

    scalar_rows = [[q(value) for value in row] for row in scalar["scalar_rows"]]
    j4_rows = [scalar_rows[i] for i, grade in enumerate(scalar["grade_labels"])
               if grade == 4]
    assert len(j4_rows) == 10 and rank(j4_rows) == 5
    null_rank = rank(null_columns)
    joined = rank(null_columns + source_columns)
    extended = [
        column + [Fraction(0) for _ in j4_rows] for column in null_columns
    ] + [
        column + [row[index] for row in j4_rows]
        for index, column in enumerate(source_columns)
    ]
    scalar_joined = rank(extended)
    report = {
        "schema": "direct-splitting-fourform330-theta12-j6-all42-selected-join-v1",
        "passed": True,
        "target_masks": masks,
        "prior_correction_null_dimension": 82,
        "selected_active_null_labels": null_labels,
        "selected_null_rank": null_rank,
        "selected_null_plus_source_rank": joined,
        "selected_source_obstruction_rank": joined - null_rank,
        "selected_null_source_scalar_rank": scalar_joined,
        "j4_scalar_rank_after_selected_rows": scalar_joined - joined,
        "selected_source_columns": [
            [[value.numerator, value.denominator] for value in column]
            for column in source_columns
        ],
        "selected_null_columns": [
            [[value.numerator, value.denominator] for value in column]
            for column in null_columns
        ],
        "bindings": {str(path.relative_to(ROOT)): digest(path) for path in paths},
        "boundary": (
            "Exact selected 16-mask j6 W320-covector-difference quotient over "
            "all 42 prior necessary sources and all 82 prior correction-null "
            "directions. Other j6 target rows, later target grades and the "
            "full first lift remain open."
        ),
    }
    output = BASE / "theta12_j6_all42_selected_join_v1.json"
    output.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(output.relative_to(ROOT)),
                      "sha256": digest(output), "null_rank": null_rank,
                      "joined_rank": joined,
                      "j4_scalar_rank_after_selected_rows": scalar_joined-joined}))


if __name__ == "__main__":
    main()
