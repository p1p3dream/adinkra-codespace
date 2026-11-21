#!/usr/bin/env python3
"""Screen the complete archived 275-channel guard image plus 36 new rows."""

import gzip
import hashlib
import json
from pathlib import Path

import direct_splitting_coupled_vector_320_t4_s2_on_s1_channel_screen_v1 as linear

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
SCREEN = BASE / "coupled_vector_320_t4_s2_joint_grade45_incremental_95f666cd014a_v2.json"
GRADE4 = BASE / "coupled_vector_320_t4_s2_grade4_holdout_residual_v1.json"
GRADE5 = BASE / "coupled_vector_320_t4_s2_joint79_fresh_grade5_full_residual_v1.json"
RESIDUAL = BASE / "coupled_vector_320_t4_s3_grade4_full_frame_join_v1.json"
OLD36 = BASE / "coupled_vector_320_t4_s3_grade4_old_k5_36_residual_image_v1.json"
OLD126 = BASE / "coupled_vector_320_t4_s3_grade4_old_k5_126_residual_image_v1.json"
OLD84P = BASE / "coupled_vector_320_t4_s3_grade4_old_k5_84p_residual_image_v1.json"
OLD84N = BASE / "coupled_vector_320_t4_s3_grade4_old_k5_84n_residual_image_v1.json"
VECTOR9 = BASE / "coupled_vector_320_t4_s3_grade4_vector9_residual_image_v1.json"
OUT = BASE / "coupled_vector_320_t4_s3_grade4_full275_guard_joint_v1.json"
PAYLOAD = BASE / "coupled_vector_320_t4_s3_grade4_full275_guard_joint_columns_v1.json.gz"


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


def sparse(rows):
    return {tuple(row[:3]): (row[3], row[4])
            for row in rows if row[3] or row[4]}


def main():
    paths = (SCREEN, GRADE4, GRADE5, RESIDUAL, OLD36, OLD126,
             OLD84P, OLD84N, VECTOR9)
    d = {path: json.loads(path.read_text()) for path in paths}
    assert all(item["passed"] for item in d.values())
    guard4 = {tuple(row[:3]) for row in d[GRADE4]["residual_rows"]}
    guard5 = {tuple(row[:3]) for row in d[GRADE5]["residual_rows"]}
    assert len(guard4) == len(guard5) == 96 and not guard4 & guard5
    guard = guard4 | guard5
    images = {}
    scales = {}
    bindings = set(paths) | {Path(__file__)}

    def add(label, scale, column):
        assert label not in images and set(column) <= guard
        images[label] = column
        scales[label] = scale

    for branch in ("36", "84p", "84n", "126"):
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
                add(f"old_k5_{branch}_copy{item5['copy']}",
                    item5["integer_source_scale"],
                    sparse(item4["rows"]) | sparse(item5["rows"]))
    for branch in ("36", "84p", "84n", "126"):
        for path5 in sorted(BASE.glob(
                f"coupled_vector_320_t4_s2_fresh_grade5_old_k6_{branch}_*_v2.json")):
            _, cols5 = load_image(path5, bindings)
            for item in cols5:
                add(f"old_k6_{branch}_copy{item['copy']}",
                    item["integer_source_scale"], sparse(item["rows"]))
    path5 = BASE / "coupled_vector_320_t4_s2_fresh_grade5_vector_k5_vector9_v1.json"
    path4 = BASE / "coupled_vector_320_t4_s2_grade4_holdout_vector9_k5_v2.json"
    receipt5, cols5 = load_image(path5, bindings)
    receipt4, cols4 = load_image(path4, bindings)
    assert receipt5["copies"] == receipt4["copies"]
    for item5, item4 in zip(cols5, cols4):
        assert item5["copy"] == item4["copy"]
        assert item5["integer_source_scale"] == item4["integer_source_scale"]
        add(f"vector_k5_vector9_copy{item5['copy']}",
            item5["integer_source_scale"],
            sparse(item4["rows"]) | sparse(item5["rows"]))
    for kind in ("scalar", "vector9"):
        path = BASE / f"coupled_vector_320_t4_s2_fresh_grade5_vector_k6_{kind}_v2.json"
        _, cols = load_image(path, bindings)
        for item in cols:
            label = f"vector_k6_{kind}_copy{item['copy']}"
            if kind == "scalar":
                label += f"_leg{item['null_leg']}"
            add(label, item.get("integer_source_scale", 1), sparse(item["rows"]))
    labels = d[SCREEN]["column_labels"]
    assert len(images) == len(labels) == 275 and set(images) == set(labels)
    assert all(scales[label] == scale for label, scale in
               zip(labels, d[SCREEN]["source_scales"]))

    new_rows = {}
    for path in (OLD36, OLD126, OLD84P, OLD84N, VECTOR9):
        receipt = d[path]
        assert receipt["residual_rows"] == list(range(100, 136))
        for item in receipt["columns"]:
            assert item["label"] not in new_rows
            assert item["source_scale"] == scales[item["label"]]
            new_rows[item["label"]] = item["values"]
    assert len(new_rows) == 24 + 38 + 34 + 34 + 13
    assert all(not any(any(pair) for pair in new_rows[label])
               for label in labels if label.startswith(("old_k5_84p_", "old_k5_84n_")))
    for label in labels:
        if label not in new_rows:
            assert label.startswith(("old_k6_", "vector_k6_"))
            new_rows[label] = [[0, 0]] * 36
    columns = []
    for label in labels:
        col = dict(images[label])
        for i, pair in enumerate(new_rows[label]):
            if any(pair):
                col[(-1, -1, i)] = tuple(pair)
        columns.append(col)
    residual = {(-1, -1, i): tuple(pair)
                for i, pair in enumerate(d[RESIDUAL]["residual_frame_values"][100:136])
                if any(pair)}
    assert len(residual) == 36
    ranks = {str(p): linear.dense_rank(columns, residual, p)
             for p in (65521, 65537)}
    payload = {
        "column_labels": labels,
        "columns": [[[key[0], key[1], key[2], pair[0], pair[1]]
                     for key, pair in sorted(column.items())]
                    for column in columns],
        "residual": [[key[0], key[1], key[2], pair[0], pair[1]]
                     for key, pair in sorted(residual.items())],
    }
    with gzip.open(PAYLOAD, "wt") as handle:
        json.dump(payload, handle, separators=(",", ":"))
    report = {
        "schema": "coupled-vector-320-t4-s3-grade4-full275-guard-joint-v1",
        "passed": True,
        "guard_grade4_keys": 96, "guard_grade5_keys": 96,
        "new_invariant_grade4_rows": 36,
        "source_columns": len(columns),
        "ranks": ranks,
        "payload": str(PAYLOAD.relative_to(ROOT)),
        "payload_sha256": sha(PAYLOAD),
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in bindings},
        "boundary": "Necessary complete recorded 275-channel image screen on 192 selected guard keys plus 36 new invariant grade-four rows. It omits the ten vector-k5 scalar columns, which have zero image on both this guard and these 36 rows. A modular rank gap is not alone a characteristic-zero exclusion unless accompanied by an exact rank upper bound or separator. No other invariant rows or source constraints are checked.",
    }
    OUT.write_text(json.dumps(report, sort_keys=True, separators=(",", ":")) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT),
          [(p, item["joint_image_rank"], item["with_grade4_residual"])
           for p, item in ranks.items()])


if __name__ == "__main__":
    main()
