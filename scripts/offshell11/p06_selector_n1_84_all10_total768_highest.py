#!/usr/bin/env python3
"""All ten type768 highest lines in physical84 x radial16 x right84/44."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import defaultdict
from pathlib import Path

import p06_grade24_h3_type768_highest_gate as spin
import p06_selector_n1_44_right84_total768_highest as pair_api
from p06_selector_n1_128_right128_total768_highest import add, exact_kernel

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
OUT = BASE / "actual-image-selector-n1-84-all10-total768-highest.json"
TARGET = (3, 3, 3, 1)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def weight(vectors, radical, right):
    return tuple(sum(spin.vw(v)[axis] for v in vectors)
                 + spin.sw(radical)[axis]
                 + sum(spin.vw(v)[axis] for v in right)
                 for axis in range(4))


def inversions(items):
    return -1 if sum(items[i] > items[j] for i in range(len(items))
                     for j in range(i + 1, len(items))) & 1 else 1


def raise_one(key, root, kind):
    left, radical, right = key
    output = defaultdict(int)
    for slot, vector in enumerate(left):
        moved = spin.vector_raise(vector, root)
        if moved is None:
            continue
        changed = list(left)
        changed[slot] = moved[0]
        if len(set(changed)) == 3:
            output[(tuple(sorted(changed)), radical, right)] += moved[1] * inversions(changed)
    moved = spin.spin_raise(radical, root)
    if moved is not None:
        output[(left, moved, right)] += 1
    for slot, vector in enumerate(right):
        moved = spin.vector_raise(vector, root)
        if moved is None:
            continue
        changed = list(right)
        changed[slot] = moved[0]
        if kind == "84" and len(set(changed)) != 3:
            continue
        phase = inversions(changed) if kind == "84" else 1
        output[(left, radical, tuple(sorted(changed)))] += moved[1] * phase
    return {key: value for key, value in output.items() if value}


def solve(kind):
    left = list(itertools.combinations(range(9), 3))
    right = (list(itertools.combinations(range(9), 3)) if kind == "84"
             else list(itertools.combinations_with_replacement(range(9), 2)))
    columns = [(l, radical, r) for l in left for radical in range(16) for r in right
               if weight(l, radical, r) == TARGET]
    expected_columns = 135 if kind == "84" else 63
    assert len(columns) == expected_columns
    rows = defaultdict(dict)
    for column, key in enumerate(columns):
        for root in range(4):
            for target, value in raise_one(key, root, kind).items():
                add(rows, ("raise", root, target), column, value)
        if kind == "44":
            trace = pair_api.metric_trace(key[2])
            add(rows, ("trace", key[0], key[1]), column, trace)
    rank, kernel = exact_kernel(rows, len(columns))
    expected_nullity = 6 if kind == "84" else 2
    assert rank == len(columns) - expected_nullity and len(kernel) == expected_nullity
    seeds = []
    for vector in kernel:
        assert all(sum(value * vector[column] for column, value in row.items()) == 0
                   for row in rows.values())
        seeds.append([{"left_threeform": list(columns[column][0]),
                       "radical_spinor": columns[column][1],
                       "right_vectors": list(columns[column][2]),
                       "coefficient": value}
                      for column, value in enumerate(vector) if value])
    return {"right_type": kind, "weight_columns": len(columns),
            "raising_trace_rows": len(rows), "rank": rank,
            "highest_multiplicity": len(kernel),
            "seed_supports": [len(seed) for seed in seeds], "highest_seeds": seeds}


def main():
    entries = [solve("84"), solve("44")]
    receipt = {
        "schema": "p06-selector-n1-84-all10-total768-highest-v1",
        "passed": True,
        "target_doubled_highest": list(TARGET),
        "entries": entries,
        "total_highest_lines": sum(item["highest_multiplicity"] for item in entries),
        "scope": "Complete abstract total768 highest basis in physical84 tensor radical16 tensor right84/44, with exact raising and right44 metric-trace constraints. Physical coordinate adapter, C_sigma integral liftability, U_phys Fhat and selector remain open.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (Path(spin.__file__), Path(pair_api.__file__))},
    }
    assert receipt["total_highest_lines"] == 8
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), [(entry["right_type"], entry["weight_columns"],
                      entry["rank"], entry["seed_supports"]) for entry in entries])


if __name__ == "__main__":
    main()
