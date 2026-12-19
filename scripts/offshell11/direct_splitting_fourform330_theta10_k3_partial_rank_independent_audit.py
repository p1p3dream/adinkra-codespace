#!/usr/bin/env python3
"""Independent rational reduction of the bounded theta10 k3 source families."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
PRIMARY = BASE / "theta10_k3_126_84_j3_partial_rank.json"
OUT = BASE / "theta10_k3_126_84_j3_partial_rank_independent_audit.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rank(columns):
    pivots = {}
    independent = []
    for index, column in enumerate(columns):
        work = {row: value for row, value in enumerate(column) if value}
        while work:
            lead = min(work)
            old = pivots.get(lead)
            if old is None:
                scale = work[lead]
                pivots[lead] = {row: value/scale for row, value in work.items()}
                independent.append(index)
                break
            factor = work[lead]
            work = {row: work.get(row, 0)-factor*old.get(row, 0)
                    for row in set(work)|set(old)}
            work = {row: value for row, value in work.items() if value}
    return len(pivots), sorted(pivots), independent


def flatten(column):
    return [Fraction(*component) for pair in column for component in pair]


def main():
    primary = json.loads(PRIMARY.read_text())
    assert primary["passed"] and primary["source_columns"] == 63
    for name, digest in primary["bindings"].items():
        assert sha(ROOT/name) == digest
    columns = []
    labels = []
    for branch in ("126", "84p", "84n"):
        first = json.loads((BASE/f"theta10_adjoint_k3_{branch}_j3_128.json").read_text())
        second = json.loads((BASE/f"theta10_adjoint_k3_{branch}_j3_16.json").read_text())
        assert first["passed"] and second["passed"]
        copies = list(range(23 if branch == "126" else 20))
        assert first["copies"] == second["copies"] == copies
        for copy in copies:
            vector = flatten(first["projected_d0_values_rational_pairs"][copy])
            vector.extend(flatten(second["projected_d0_values_rational_pairs"][copy]))
            assert len(vector) == 200
            columns.append(vector)
            labels.append([branch, copy])
    assert labels == primary["source_labels"]
    target128 = json.loads((BASE/"theta9_pair_j3_128.json").read_text())
    target16 = json.loads((BASE/"theta9_pair_j3_16_sector_v2.json").read_text())
    defect = [Fraction(value) for pair in target128["projected_momentum_values"]
              for value in pair]
    defect.extend(Fraction(value) for pair in target16["projected_momentum_values"]
                  for value in pair)
    assert len(defect) == 200
    source_rank, pivot_rows, independent = rank(columns)
    augmented_rank, _, _ = rank(columns + [defect])
    assert source_rank == 54 and augmented_rank == 55
    assert pivot_rows == primary["source_pivot_rows"]
    assert [labels[i] for i in independent] == primary["independent_source_labels"]
    separator = primary["exact_left_separator"]
    weights = {row: Fraction(num, den) for row, num, den in separator["rows"]}
    assert len(weights) == 21
    assert all(sum(weights.get(i, 0)*value for i, value in enumerate(column)) == 0
               for column in columns)
    response = sum(weights.get(i, 0)*value for i, value in enumerate(defect))
    assert response == Fraction(*separator["defect_response"]) != 0
    report = {
        "schema": "direct-splitting-fourform330-theta10-k3-partial-rank-independent-v1",
        "passed": True,
        "primary_sha256": sha(PRIMARY),
        "exact_source_rank": source_rank,
        "exact_defect_augmented_rank": augmented_rank,
        "source_pivot_rows": pivot_rows,
        "independent_source_labels": [labels[i] for i in independent],
        "separator_support": len(weights),
        "separator_annihilates_all_63_columns": True,
        "separator_defect_response": [response.numerator, response.denominator],
        "scope": "Rational audit of all63 saved k3/type126 and type84p/n columns on the complete 100-singlet j3 target. This excludes only this bounded source family; k3/type36 and all k4 correction channels remain open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+"\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
