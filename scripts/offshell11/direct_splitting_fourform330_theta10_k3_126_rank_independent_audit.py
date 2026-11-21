#!/usr/bin/env python3
"""Independent characteristic-zero rank of the k3/type126 j3 target screen."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
SOURCE = BASE / "theta10_adjoint_k3_126_j3_128_validation.json"
PRIMARY = BASE / "theta10_k3_126_all23_j3_128_rank.json"
TARGET = BASE / "theta9_pair_j3_128.json"
OUT = BASE / "theta10_k3_126_all23_j3_128_rank_independent_audit.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rank(columns):
    pivots = {}
    independent = []
    for index, column in enumerate(columns):
        work = {row: value for row, value in enumerate(column) if value}
        while work:
            lead = min(work)
            pivot = pivots.get(lead)
            if pivot is None:
                scale = work[lead]
                pivots[lead] = {row: value / scale for row, value in work.items()}
                independent.append(index)
                break
            scale = work[lead]
            work = {row: work.get(row, 0) - scale * pivot.get(row, 0)
                    for row in set(work) | set(pivot)}
            work = {row: value for row, value in work.items() if value}
    return len(pivots), sorted(pivots), independent


def main():
    source = json.loads(SOURCE.read_text())
    primary = json.loads(PRIMARY.read_text())
    target = json.loads(TARGET.read_text())
    assert source["passed"] and primary["passed"] and target["passed"]
    assert source["copies"] == list(range(23))
    columns = []
    for column in source["projected_d0_values_rational_pairs"]:
        assert len(column) == 56
        columns.append([Fraction(*component) for pair in column for component in pair])
    assert len(columns) == 23 and all(len(x) == 112 for x in columns)
    defect = [Fraction(value) for pair in target["projected_momentum_values"] for value in pair]
    assert len(defect) == 112
    source_rank, pivots, copies = rank(columns)
    augmented_rank, _, _ = rank(columns + [defect])
    assert source_rank == 20 and augmented_rank == 21
    assert all(column[56] == 0 for column in columns)
    assert defect[56] == -7434240
    assert pivots == list(range(0, 40, 2))
    assert copies == list(range(20))
    report = {
        "schema": "direct-splitting-fourform330-theta10-k3-126-j3-rank-independent-v1",
        "passed": True,
        "source_rank_over_Q": source_rank,
        "defect_augmented_rank_over_Q": augmented_rank,
        "source_pivot_rows": pivots,
        "independent_copies": copies,
        "exact_left_separator": {"row": 56, "source_column_values": [str(x[56]) for x in columns],
                                  "defect_value": str(defect[56])},
        "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in (SOURCE, PRIMARY, TARGET)},
        "scope": "Independent rational reduction of the saved complete k3/type126 23-column j3/type128 image. Only this source subfamily is excluded from correcting the selected defect row; remaining theta10 channels are open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
