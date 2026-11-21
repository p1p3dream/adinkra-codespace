#!/usr/bin/env python3
"""Independent exact replay of ten k5-annihilating j4 target differences."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import direct_splitting_fourform330_d1_320_theta12_adjoint_sector as adj


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
PRIMARY = BASE / "theta12_j4_ten_pair_exact.json"
OLD = BASE / "theta12_necessary_j012_rank.json"
JOINT = BASE / "theta12_j0123_42term_joint_36_84p_84n_126.json"
DEFECT = BASE / "theta12_j4_two_j2_witnesses.json"
OUT = BASE / "theta12_j4_ten_pair_independent_audit_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def q(pair):
    return Fraction(pair[0], pair[1])


def exact_rank(columns):
    basis = {}
    for column in columns:
        work = {i: value for i, value in enumerate(column) if value}
        for pivot in sorted(basis):
            coefficient = work.get(pivot, 0)
            if not coefficient:
                continue
            for row, value in basis[pivot].items():
                new = work.get(row, 0) - coefficient * value
                if new:
                    work[row] = new
                else:
                    work.pop(row, None)
        if work:
            pivot = min(work)
            scale = work[pivot]
            basis[pivot] = {row: value / scale for row, value in work.items()}
    return len(basis)


def main():
    primary, old, joint, defect = [json.loads(path.read_text())
                                   for path in (PRIMARY, OLD, JOINT, DEFECT)]
    assert all(x["passed"] for x in (primary, old, joint, defect))
    assert len(joint["source_labels"]) == primary["source_columns_k0_4"] == 249
    for name, digest in primary["bindings"].items():
        assert sha(Path(name)) == digest
    paths = [PRIMARY, OLD, JOINT, DEFECT]
    old_index = {tuple(label): i for i, label in enumerate(old["source_labels"])}
    j3 = {}
    j4 = {}
    for k in (3, 4):
        for branch in ("36", "84p", "84n", "126"):
            for typ in ("16", "128"):
                path = BASE / f"theta12_adjoint_k{k}_{branch}_j3_{typ}.json"
                j3[k, branch, typ] = json.loads(path.read_text())
                assert j3[k, branch, typ]["passed"]
                paths.append(path)
    for branch in ("36", "84p", "84n", "126"):
        path = BASE / f"theta12_adjoint_k4_{branch}_j4_16.json"
        j4[branch] = json.loads(path.read_text())
        assert j4[branch]["passed"]
        paths.append(path)
    columns = []
    for label in joint["source_labels"]:
        k, typ, branch, copy = label
        vector = ([q(row[old_index[tuple(label)]]) for row in old["matrix_rows"]]
                  if k <= 3 else [Fraction(0)] * 160)
        for target, count in (("16", 48), ("128", 68)):
            if k < 3:
                vector.extend([Fraction(0)] * (2 * count))
            else:
                values = j3[k, branch, target]["projected_d0_values_rational_pairs"][copy]
                assert len(values) == count
                vector.extend(q(component) for pair in values for component in pair)
        assert len(vector) == 392
        if k == 4:
            values = j4[branch]["projected_d0_values_rational_pairs"][copy]
            assert len(values) == 72
            vector.extend(q(values[r][0]) - q(values[r + 36][0]) for r in range(10))
        else:
            vector.extend([Fraction(0)] * 10)
        columns.append(vector)
    assert all(len(col) == 402 for col in columns)
    query_checks = []
    for label, branch in (("36", "36"), ("84", "84p"),
                          ("84", "84n"), ("126", "126")):
        query, terms, target, target_path = adj.query(5, label, branch, 4, "16")
        assert target["paired_invariant_target_dimension"] == 72
        checked = 0
        for by_key in query.values():
            for rows in by_key.values():
                checked += 1
                for r in range(10):
                    assert rows.get(r, (0, 0)) == rows.get(r + 36, (0, 0))
        producer = next(x for x in primary["k5_pre_adjoint_identity"]
                        if x["branch"] == branch)
        assert checked == producer["query_keys"]
        assert terms == producer["raw_terms"]
        query_checks.append({"branch": branch, "query_keys": checked,
                             "all_ten_pre_adjoint_pairs_equal": True})
        paths.append(target_path)
    rank = exact_rank(columns)
    assert rank == primary["source_rank"] == 193
    fixed = []
    for witness in range(2):
        values = defect["sectors"]["16"]["outputs"][witness]
        responses = [q(values[r][0]) - q(values[r + 36][0]) for r in range(10)]
        assert [[x.numerator, x.denominator] for x in responses] == (
            primary["defect_responses"][witness])
        fixed.append([Fraction(0)] * 392 + responses)
    assert exact_rank(columns + fixed) == primary["augmented_rank"] == 195
    pairings = []
    mutation_hit = None
    for dual in primary["duals"]:
        weights = {row: q(value) for row, value in dual["rows"]}
        assert len(weights) >= 100
        for col in columns:
            assert sum(weights.get(i, 0) * x for i, x in enumerate(col)) == 0
        response = [sum(weights.get(i, 0) * x for i, x in enumerate(d))
                    for d in fixed]
        assert [[x.numerator, x.denominator] for x in response] == dual["defect_pairings"]
        pairings.append(response)
        if mutation_hit is None:
            mutation_hit = next((row for row, value in weights.items() if value), None)
    determinant = pairings[0][0] * pairings[1][1] - pairings[0][1] * pairings[1][0]
    assert [determinant.numerator, determinant.denominator] == (
        primary["dual_response_determinant"])
    assert determinant and mutation_hit is not None
    out = {
        "schema": "theta12-j4-ten-pair-independent-audit-v1",
        "passed": True,
        "bindings": {str(path.relative_to(ROOT)): sha(path) for path in paths},
        "source_columns": 249, "target_rows": 402,
        "source_exact_rank": rank, "augmented_exact_rank": 195,
        "k5_full_weight_pre_adjoint_checks": query_checks,
        "two_duals_annihilate_all_source_columns": True,
        "dual_defect_determinant": [determinant.numerator, determinant.denominator],
        "one_row_mutation_detectable": True,
        "scope": "Exact ten-pair necessary quotient for the two displayed theta10 leading/correction witnesses. All k5 branches annihilate the ten pairs before highest projection. Two exact duals separate both fixed residuals. Other theta10 symbols, alternative lower corrections and higher target grades remain open.",
    }
    assert not OUT.exists()
    OUT.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
