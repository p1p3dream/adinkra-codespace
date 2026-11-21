#!/usr/bin/env python3
"""Jointly screen the new grade-four residual and archived 192 guard keys."""

import gzip
import hashlib
import json
from pathlib import Path

import direct_splitting_coupled_vector_320_t4_s3_grade4_old36126_joint_screen_v1 as screen

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
GRADE4 = BASE / "coupled_vector_320_t4_s2_grade4_holdout_residual_v1.json"
GRADE5 = BASE / "coupled_vector_320_t4_s2_joint79_fresh_grade5_full_residual_v1.json"
RESIDUAL = BASE / "coupled_vector_320_t4_s3_grade4_full_frame_join_v1.json"
IMAGE36 = BASE / "coupled_vector_320_t4_s3_grade4_old_k5_36_residual_image_v1.json"
IMAGE126 = BASE / "coupled_vector_320_t4_s3_grade4_old_k5_126_residual_image_v1.json"
OUT = BASE / "coupled_vector_320_t4_s3_grade4_old36126_guard_joint_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_image(path, bindings):
    receipt = json.loads(path.read_text())
    assert receipt["passed"] and receipt["target_keys"] == 96
    payload = ROOT / receipt["payload"]
    assert sha(payload) == receipt["payload_sha256"]
    bindings.update((path, payload))
    with gzip.open(payload, "rt") as handle:
        return receipt, json.load(handle)["columns"]


def determinant(rows, modulus):
    matrix = [[int(value) % modulus for value in row] for row in rows]
    size = len(matrix)
    assert all(len(row) == size for row in matrix)
    det = 1
    for j in range(size):
        pivot = next((i for i in range(j, size) if matrix[i][j]), None)
        if pivot is None:
            return 0
        if pivot != j:
            matrix[j], matrix[pivot] = matrix[pivot], matrix[j]
            det = -det
        value = matrix[j][j]
        det = det * value % modulus
        inverse = pow(value, modulus - 2, modulus)
        for i in range(j + 1, size):
            factor = matrix[i][j] * inverse % modulus
            for k in range(j, size):
                matrix[i][k] = (matrix[i][k] - factor * matrix[j][k]) % modulus
    return det % modulus


def main():
    g4, g5, residual, image36, image126 = [json.loads(path.read_text())
                                          for path in (GRADE4, GRADE5, RESIDUAL,
                                                       IMAGE36, IMAGE126)]
    assert all(d["passed"] for d in (g4, g5, residual, image36, image126))
    keys4 = [tuple(row[:3]) for row in g4["residual_rows"]]
    keys5 = [tuple(row[:3]) for row in g5["residual_rows"]]
    assert len(keys4) == len(set(keys4)) == 96
    assert len(keys5) == len(set(keys5)) == 96
    assert not set(keys4) & set(keys5)
    keys = keys4 + keys5
    wanted = set(keys)
    guard_columns = {}
    bindings = {GRADE4, GRADE5, RESIDUAL, IMAGE36, IMAGE126, Path(__file__)}
    for branch in ("36", "126"):
        for path5 in sorted(BASE.glob(
                f"coupled_vector_320_t4_s2_fresh_grade5_old_k5_{branch}_*_v2.json")):
            name4 = path5.name.replace("fresh_grade5", "grade4_holdout")
            path4 = BASE / name4
            if not path4.exists():
                path4 = BASE / name4.replace("_v2.json", "_v1.json")
            assert path4.exists()
            receipt5, cols5 = load_image(path5, bindings)
            receipt4, cols4 = load_image(path4, bindings)
            assert receipt5["copies"] == receipt4["copies"]
            for item5, item4 in zip(cols5, cols4):
                assert item5["copy"] == item4["copy"]
                assert item5["integer_source_scale"] == item4["integer_source_scale"]
                label = f"old_k5_{branch}_copy{item5['copy']}"
                assert label not in guard_columns
                values = {tuple(row[:3]): row[3:5]
                          for row in item4["rows"] + item5["rows"]
                          if row[3] or row[4]}
                assert set(values) <= wanted
                guard_columns[label] = (item5["integer_source_scale"],
                                        [values.get(key, [0, 0]) for key in keys])
    columns = image36["columns"] + image126["columns"]
    assert len(columns) == len(guard_columns) == 62
    for item in columns:
        assert item["label"] in guard_columns
        assert item["source_scale"] == guard_columns[item["label"]][0]
    rhs = [[0, 0]] * 192 + residual["residual_frame_values"][100:136]
    assert len(rhs) == 228
    matrix = [[(guard_columns[item["label"]][1][i]
                if i < 192 else item["values"][i - 192])[part]
               for item in columns]
              for i in range(228) for part in (0, 1)]
    flat_rhs = [pair[part] for pair in rhs for part in (0, 1)]
    ranks = {}
    for prime in (65521, 65537):
        image_rank = screen.rank(matrix, prime)
        augmented_matrix = [row + [value] for row, value in zip(matrix, flat_rhs)]
        aug_rank = screen.rank(augmented_matrix, prime)
        assert image_rank[0] == 62 and aug_rank[0] == 63
        image_minor = determinant([matrix[i] for i in image_rank[2]], prime)
        augmented_minor = determinant([augmented_matrix[i] for i in aug_rank[2]], prime)
        assert image_minor and augmented_minor
        ranks[str(prime)] = {"image_rank": image_rank[0],
                             "augmented_rank": aug_rank[0],
                             "image_minor_det_mod_p": image_minor,
                             "augmented_minor_det_mod_p": augmented_minor,
                             "image_pivot_columns": image_rank[1],
                             "image_independent_rows": image_rank[2],
                             "augmented_pivot_columns": aug_rank[1],
                             "augmented_independent_rows": aug_rank[2]}
    report = {
        "schema": "coupled-vector-320-t4-s3-grade4-old36126-guard-joint-v1",
        "passed": True,
        "guard_grade4_keys": 96, "guard_grade5_keys": 96,
        "new_invariant_grade4_rows": 36,
        "columns": [item["label"] for item in columns],
        "modular_ranks": ranks,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in bindings},
        "boundary": "Necessary 192 selected guard plus 36 invariant-row screen for homogeneous old-k5 36/126 changes. It is not a complete grade-four/five invariant-frame image or a source-constraint test. A modular rank gap needs an exact separator unless the image rank equals the number of columns.",
    }
    OUT.write_text(json.dumps(report, sort_keys=True, separators=(",", ":")) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT),
          [(p, d["image_rank"], d["augmented_rank"]) for p, d in ranks.items()])


if __name__ == "__main__":
    main()
