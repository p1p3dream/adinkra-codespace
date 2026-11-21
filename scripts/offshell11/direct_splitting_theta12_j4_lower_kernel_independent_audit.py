#!/usr/bin/env python3
"""Replay two lower-neutral correction variations from original sector columns."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
PRIMARY = BASE / "theta12_j4_two_row_lower_kernel.json"
OLD = BASE / "theta12_necessary_j012_rank.json"
JOINT = BASE / "theta12_j0123_42term_joint_36_84p_84n_126.json"
J4 = BASE / "theta12_adjoint_k4_84n_j4_16.json"
OUT = BASE / "theta12_j4_two_row_lower_kernel_independent_audit_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def q(pair):
    return Fraction(pair[0], pair[1])


def main():
    primary, old, joint, j4 = [json.loads(path.read_text())
                               for path in (PRIMARY, OLD, JOINT, J4)]
    assert all(x["passed"] for x in (primary, old, joint, j4))
    assert primary["source_columns"] == len(joint["source_labels"]) == 249
    assert primary["lower_rank"] == joint["rank"] == 185
    old_index = {tuple(label): i for i, label in enumerate(old["source_labels"])}
    sector = {}
    paths = [PRIMARY, OLD, JOINT, J4]
    for k in (3, 4):
        for branch in ("36", "84p", "84n", "126"):
            for typ in ("16", "128"):
                path = BASE / f"theta12_adjoint_k{k}_{branch}_j3_{typ}.json"
                sector[k, branch, typ] = json.loads(path.read_text())
                assert sector[k, branch, typ]["passed"]
                paths.append(path)
    results = []
    for exemplar in primary["exemplars"]:
        lower = [Fraction(0)] * 392
        upper = [Fraction(0), Fraction(0)]
        support = exemplar["support"]
        for index, pair in support:
            coefficient = q(pair)
            k, typ, branch, copy = joint["source_labels"][index]
            if k <= 3:
                ix = old_index[(k, typ, branch, copy)]
                for i, row in enumerate(old["matrix_rows"]):
                    lower[i] += coefficient * q(row[ix])
            if k >= 3:
                for target, start, count in (("16", 160, 48), ("128", 256, 68)):
                    values = sector[k, branch, target]["projected_d0_values_rational_pairs"][copy]
                    assert len(values) == count
                    for r, value in enumerate(values):
                        lower[start + 2*r] += coefficient * q(value[0])
                        lower[start + 2*r + 1] += coefficient * q(value[1])
            if k == 4 and branch == "84n":
                values = j4["projected_d0_values_rational_pairs"][copy]
                for r in (0, 1):
                    upper[r] += coefficient * (q(values[r][0]) - q(values[r + 36][0]))
        assert not any(lower)
        assert upper == [q(x) for x in exemplar["row_responses"]]
        results.append(upper)
    determinant = results[0][0] * results[1][1] - results[0][1] * results[1][0]
    assert [determinant.numerator, determinant.denominator] == primary["response_determinant"]
    assert determinant
    out = {
        "schema": "theta12-j4-two-row-lower-kernel-independent-audit-v1",
        "passed": True,
        "bindings": {str(path.relative_to(ROOT)): sha(path) for path in paths},
        "exemplars": len(results),
        "all_392_lower_rows_zero_per_exemplar": True,
        "two_upper_responses_independent": True,
        "determinant": [determinant.numerator, determinant.denominator],
        "scope": "Exact replay of both displayed lower-neutral k0..4 correction variations against original j0..3 sector receipts and j4 k4/84n row differences. It defeats the two-row k5 separator as a no-lift certificate. Other j4 coordinates and full first lift remain open.",
    }
    assert not OUT.exists()
    OUT.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
