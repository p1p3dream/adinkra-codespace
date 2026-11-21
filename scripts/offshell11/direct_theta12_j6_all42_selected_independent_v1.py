#!/usr/bin/env python3
"""Independent sparse assembly of the exact selected j6 quotient."""

from collections import defaultdict
from fractions import Fraction
import hashlib
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
PRODUCER = BASE / "theta12_j6_all42_selected_join_v1.json"
OUT = BASE / "theta12_j6_all42_selected_independent_v1.json"


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read(path):
    return json.loads(path.read_text())


def f(value):
    return Fraction(*value)


def parse_tsv(path):
    lines = path.read_text().splitlines()
    dimensions = [int(x) for x in lines[0].split()]
    rows = {}
    for line in lines[1:]:
        parts = line.split()
        rows[int(parts[0])] = {int(k): Fraction(v) for k, v in
                               (cell.split(":") for cell in parts[1:])}
    assert len(rows) == dimensions[0]
    return dimensions, rows


def rank(vectors):
    echelon = {}
    for source in vectors:
        vector = list(source)
        for pivot in sorted(echelon):
            if vector[pivot]:
                multiplier = vector[pivot]
                vector = [x - multiplier * y for x, y in zip(vector, echelon[pivot])]
        pivot = next((i for i, x in enumerate(vector) if x), None)
        if pivot is not None:
            leading = vector[pivot]
            echelon[pivot] = [x / leading for x in vector]
    return len(echelon)


def sparse_combine(weights, columns, width=32):
    answer = [Fraction(0) for _ in range(width)]
    for label, weight in weights.items():
        column = columns[label]
        for i, value in enumerate(column):
            answer[i] += weight * value
    return answer


def load_batches(kind, starts, counts, paths):
    result = []
    masks = None
    for start, count in zip(starts, counts):
        path = BASE / f"theta12_j6_all42_{kind}_copy{start:02d}_{count:02d}_v1.json"
        paths.append(path)
        data = read(path)
        assert data["passed"] and data["kind"] == kind
        assert data["start"] == start and data["count"] == count
        for name, digest in data["bindings"].items():
            assert sha(ROOT / name) == digest
        if masks is None:
            masks = data["target_masks"]
        assert data["target_masks"] == masks
        for item in data["responses"]:
            column = [f(pair) for complex_pair in item for pair in complex_pair]
            assert len(column) == 32
            result.append(column)
    return masks, result


def main():
    assert PRODUCER.exists() and not OUT.exists()
    paths = [PRODUCER]
    producer = read(PRODUCER)
    assert producer["schema"] == "direct-splitting-fourform330-theta12-j6-all42-selected-join-v1"
    for name, digest in producer["bindings"].items():
        path = ROOT / name
        assert sha(path) == digest
        paths.append(path)
    masks, physical = load_batches("source", [0, 8, 16, 24], [8] * 4, paths)
    masks2, correction = load_batches("correction", list(range(0, 51, 8)),
                                       [8] * 6 + [3], paths)
    assert masks == masks2 == producer["target_masks"] and len(masks) == 16
    assert len(physical) == 32 and len(correction) == 51

    relation_path = BASE / "theta10_j0123_lift_relation_basis.json"
    scalar_path = BASE / "theta12_full_j5_exact_survivor_scalar_v1.json"
    source_path = BASE / "theta12_full_j5_exact_source_kernel_v3.tsv"
    correction_path = BASE / "theta12_full_j5_exact_source_kernel_v3.tsv.corrections"
    null_path = BASE / "theta12_full_j5_exact_source_kernel_v3.tsv.correction_null"
    paths.extend((relation_path, scalar_path, source_path, correction_path, null_path))
    relation = read(relation_path)
    scalar = read(scalar_path)
    _, source_kernel = parse_tsv(source_path)
    _, source_correction = parse_tsv(correction_path)
    _, correction_null = parse_tsv(null_path)
    assert len(source_kernel) == len(source_correction) == 42
    assert len(correction_null) == 82
    labels = [tuple(label) for label in relation["source_labels"]]

    # First collapse each lower first-lift relation to the physical k6/84n
    # coefficients, then apply the 42-dimensional correction kernel.
    lower_to_physical = []
    for lower in relation["fifty_joint_relations"]:
        weights = defaultdict(Fraction)
        for block_index, block_weight in lower:
            if block_index < 249:
                continue
            for source_index, source_weight in relation["p0_kernel_vectors"][block_index - 249]:
                k, typ, branch, copy = labels[source_index]
                if k == 6 and (typ, branch) == ("84", "84n"):
                    weights[copy] += f(block_weight) * f(source_weight)
        lower_to_physical.append(weights)
    assert len(lower_to_physical) == 50

    source_columns = []
    ordered = sorted(source_kernel)
    for free in ordered:
        lower = {free: Fraction(1)}
        for pivot, value in source_kernel[free].items():
            lower[pivot] = lower.get(pivot, Fraction(0)) - value
        physical_weights = defaultdict(Fraction)
        for lower_index, weight in lower.items():
            for copy, value in lower_to_physical[lower_index].items():
                physical_weights[copy] += weight * value
        correction_weights = {index - 517: weight for index, weight in
                              source_correction[free].items() if 517 <= index <= 567}
        left = sparse_combine(physical_weights, physical)
        right = sparse_combine(correction_weights, correction)
        source_columns.append([x + y for x, y in zip(left, right)])

    null_labels = []
    null_columns = []
    for free in sorted(correction_null):
        weights = {index - 517: value for index, value in
                   correction_null[free].items() if 517 <= index <= 567}
        if weights:
            null_labels.append(free)
            null_columns.append(sparse_combine(weights, correction))
    assert null_labels == list(range(560, 568)) and len(null_columns) == 8
    assert source_columns == [[f(x) for x in col] for col in producer["selected_source_columns"]]
    assert null_columns == [[f(x) for x in col] for col in producer["selected_null_columns"]]

    j4_scalar = [list(map(f, row)) for row, grade in
                 zip(scalar["scalar_rows"], scalar["grade_labels"]) if grade == 4]
    assert len(j4_scalar) == 10 and rank(j4_scalar) == 5
    rnull = rank(null_columns)
    rjoint = rank(null_columns + source_columns)
    extended = [row + [Fraction(0)] * 10 for row in null_columns]
    extended.extend(row + [scalar_row[i] for scalar_row in j4_scalar]
                    for i, row in enumerate(source_columns))
    rscalar = rank(extended)
    assert (rnull, rjoint, rscalar) == (
        producer["selected_null_rank"], producer["selected_null_plus_source_rank"],
        producer["selected_null_source_scalar_rank"])
    report = {
        "schema": "direct-theta12-j6-all42-selected-independent-v1",
        "passed": True,
        "target_masks": 16,
        "prior_correction_null_dimension": 82,
        "selected_active_null_labels": null_labels,
        "selected_null_rank": rnull,
        "selected_joint_rank": rjoint,
        "selected_source_obstruction_rank": rjoint - rnull,
        "selected_scalar_augmented_rank": rscalar,
        "j4_scalar_rank_after_selected_rows": rscalar - rjoint,
        "source_columns_reassembled_exactly": 42,
        "null_columns_reassembled_exactly": 8,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in dict.fromkeys(paths)},
        "scope": "Exact sparse independent reassembly of the selected 16-mask j6 responses for all42 lower-liftable sources and all82 prior correction-null directions, with exact rational selected-rank and j4 scalar augmentation. It is only a necessary selected-row gate, not a complete j6 target or full first lift."
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
