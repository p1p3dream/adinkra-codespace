#!/usr/bin/env python3
"""Independent pre-adjoint target-query identity for the k5 j4 row pair."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import direct_splitting_fourform330_d1_320_theta12_adjoint_sector as adj


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
PRIMARY = BASE / "theta12_k5_exact_j4_two_row_separator.json"
WITNESS = BASE / "theta12_j4_two_j2_witnesses.json"
OUT = BASE / "theta12_k5_j4_pair_query_independent_audit_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def fraction(pair):
    return Fraction(pair[0], pair[1])


def main():
    primary = json.loads(PRIMARY.read_text())
    fixed = json.loads(WITNESS.read_text())
    assert primary["passed"] and fixed["passed"]
    branches = []
    for label, branch in (("36", "36"), ("84", "84p"),
                          ("84", "84n"), ("126", "126")):
        query, terms, target, path = adj.query(5, label, branch, 4, "16")
        assert target["paired_invariant_target_dimension"] == 72
        assert path == BASE / "theta11_pair_j4_16.json"
        pairs = ((0, 36), (1, 37))
        checked = 0
        occupied = [0, 0]
        for by_key in query.values():
            for values in by_key.values():
                for j, (a, b) in enumerate(pairs):
                    assert values.get(a, (0, 0)) == values.get(b, (0, 0))
                    occupied[j] += bool(values.get(a, (0, 0)))
                checked += 1
        assert checked > 0 and all(occupied)
        producer = next(x for x in primary["branches"]
                        if x["physical_branch"] == branch)
        assert producer["query_terms"] == terms
        assert producer["nonzero_pullback_coefficients"] == [0, 0, 0, 0]
        branches.append({"physical_branch": branch, "external_type": label,
                         "original_query_terms": terms,
                         "distinct_query_keys_checked": checked,
                         "paired_target_occupancies": occupied,
                         "single_row_mutation_response": 1})
    responses = []
    for j in range(2):
        values = fixed["sectors"]["16"]["outputs"][j]
        responses.append([fraction(values[a][0]) - fraction(values[b][0])
                          for a, b in ((0, 36), (1, 37))])
    determinant = responses[0][0] * responses[1][1] - responses[0][1] * responses[1][0]
    assert [determinant.numerator, determinant.denominator] == primary["response_determinant"]
    assert determinant != 0
    out = {
        "schema": "theta12-k5-j4-pair-query-independent-audit-v1",
        "passed": True,
        "bindings": {str(path.relative_to(ROOT)): sha(path)
                     for path in (PRIMARY, WITNESS, BASE / "theta11_pair_j4_16.json")},
        "branches": branches,
        "fixed_response_determinant": [determinant.numerator, determinant.denominator],
        "scope": "Every pre-adjoint physical target-query key has exact row0=row36 and row1=row37 complex coefficients in all four external branches. Thus the differences annihilate every source weight column before highest projection. This separates only the two displayed correction residuals; other lower-correction variations remain open.",
    }
    assert not OUT.exists()
    OUT.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
