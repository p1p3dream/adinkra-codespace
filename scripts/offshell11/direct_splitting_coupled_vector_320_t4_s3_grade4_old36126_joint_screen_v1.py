#!/usr/bin/env python3
"""Screen old-k5 36/126 images against the 36-row grade-four residual."""

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
RESIDUAL = BASE / "coupled_vector_320_t4_s3_grade4_full_frame_join_v1.json"
IMAGE36 = BASE / "coupled_vector_320_t4_s3_grade4_old_k5_36_residual_image_v1.json"
IMAGE126 = BASE / "coupled_vector_320_t4_s3_grade4_old_k5_126_residual_image_v1.json"
OUT = BASE / "coupled_vector_320_t4_s3_grade4_old36126_joint_screen_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rank(matrix, modulus):
    pivots = {}
    independent_rows = []
    for index, row in enumerate(matrix):
        reduced = [int(value) % modulus for value in row]
        for column in sorted(pivots):
            pivot = pivots[column]
            if reduced[column]:
                factor = reduced[column]
                for j in range(column, len(row)):
                    reduced[j] = (reduced[j] - factor * pivot[j]) % modulus
        column = next((j for j, value in enumerate(reduced) if value), None)
        if column is None:
            continue
        inverse = pow(reduced[column], modulus - 2, modulus)
        pivots[column] = [(value * inverse) % modulus for value in reduced]
        independent_rows.append(index)
    return len(pivots), sorted(pivots), independent_rows


def main():
    residual, image36, image126 = [json.loads(path.read_text())
                                   for path in (RESIDUAL, IMAGE36, IMAGE126)]
    assert all(d["passed"] for d in (residual, image36, image126))
    assert len(image36["columns"]) == 24 and len(image126["columns"]) == 38
    assert image36["residual_rows"] == image126["residual_rows"] == list(range(100, 136))
    values = residual["residual_frame_values"][100:136]
    assert all(any(pair) for pair in values)
    columns = image36["columns"] + image126["columns"]
    matrix = [[column["values"][i][part] for column in columns]
              for i in range(36) for part in (0, 1)]
    rhs = [values[i][part] for i in range(36) for part in (0, 1)]
    ranks = {}
    for p in (65521, 65537):
        image = rank(matrix, p)
        augmented = rank([row + [value] for row, value in zip(matrix, rhs)], p)
        ranks[str(p)] = {"image_rank": image[0],
                         "augmented_rank": augmented[0],
                         "image_pivot_columns": image[1],
                         "image_independent_rows": image[2],
                         "augmented_pivot_columns": augmented[1],
                         "augmented_independent_rows": augmented[2]}
    report = {
        "schema": "coupled-vector-320-t4-s3-grade4-old36126-joint-screen-v1",
        "passed": True,
        "residual_rows": list(range(100, 136)),
        "image_columns": [column["label"] for column in columns],
        "modular_ranks": ranks,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (RESIDUAL, IMAGE36, IMAGE126, Path(__file__))},
        "boundary": "Necessary 36-row image screen only. Even rank equality here does not preserve the other 100 grade-four rows, the closed grade-five frame, or source constraints. A modular rank deficiency excluding a rational fit requires an exact characteristic-zero separator unless the image rank equals its column count.",
    }
    OUT.write_text(json.dumps(report, sort_keys=True, separators=(",", ":")) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT),
          [(p, d["image_rank"], d["augmented_rank"]) for p, d in ranks.items()])


if __name__ == "__main__":
    main()
