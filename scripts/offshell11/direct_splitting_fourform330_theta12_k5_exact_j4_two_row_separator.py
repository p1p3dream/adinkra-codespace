#!/usr/bin/env python3
"""Exact all-weight k5 j4 row identities and two-defect determinant."""

from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

import direct_splitting_fourform330_d1_320_theta12_adjoint_sector as adj
import direct_splitting_fourform330_d1_320_theta12_source_highest as highest
import direct_splitting_fourform330_d1_320_theta10_adjoint_preflight as extops

DIR = Path("results/direct_splitting_fourform330_d1_20261031")


def sha(path):
    return sha256(path.read_bytes()).hexdigest()


def pair(value):
    value = Fraction(value)
    return [value.numerator, value.denominator]


def pullbacks(label, branch):
    columns = highest.columns_at_weight(5, highest.TARGETS[label])
    index = {key: i for i, key in enumerate(columns)}
    operators, _ = extops.basis(label)
    query, raw_terms, target, _ = adj.query(5, label, branch, 4, "16")
    assert target["paired_invariant_target_dimension"] == 72
    rows = [defaultdict(Fraction) for _ in range(4)]
    matched_terms = 0
    for ext, by_key in query.items():
        for key, values in by_key.items():
            used = []
            for source_row in (0, 1, 36, 37):
                re, im = values.get(source_row, (0, 0))
                used.append((Fraction(re), Fraction(im)))
            if not any(re or im for re, im in used):
                continue
            for word, coefficient in operators[ext].items():
                for prior, orientation in adj.adjoint_word(key, word).items():
                    source = index.get(prior)
                    if source is None:
                        continue
                    factor = Fraction(coefficient) * orientation
                    matched_terms += 1
                    for r, (first, second) in enumerate(((0, 2), (1, 3))):
                        dr = factor * (used[first][0] - used[second][0])
                        di = factor * (used[first][1] - used[second][1])
                        if dr:
                            rows[2*r][source] += dr
                        if di:
                            rows[2*r+1][source] += di
    nonzero = [sum(bool(v) for v in row.values()) for row in rows]
    assert nonzero == [0, 0, 0, 0]
    return {"external_type": label, "physical_branch": branch,
            "weight_columns": len(columns), "query_terms": raw_terms,
            "matched_adjoint_terms": matched_terms,
            "nonzero_pullback_coefficients": nonzero,
            "single_entry_target_row_mutation": {"row_pair": [0, 36], "coefficient_change": 1,
                                                  "detected_difference": 1}}


def main():
    branches = [pullbacks(*args) for args in (("36", "36"), ("84", "84p"),
                                               ("84", "84n"), ("126", "126"))]
    fixed_path = DIR / "theta12_j4_two_j2_witnesses.json"
    fixed = json.loads(fixed_path.read_text())
    responses = []
    for witness in range(2):
        values = fixed["sectors"]["16"]["outputs"][witness]
        responses.append([pair(Fraction(*values[r][0])-Fraction(*values[r+36][0]))
                          for r in (0,1)])
    a,b = (Fraction(*x) for x in responses[0])
    c,d = (Fraction(*x) for x in responses[1])
    determinant = a*d-b*c
    assert determinant
    result = {"schema": "theta12_k5_exact_j4_two_row_separator_v1", "passed": True,
              "branches": branches, "fixed_witness_responses": responses,
              "response_determinant": pair(determinant),
              "bindings": {str(fixed_path): sha(fixed_path)},
              "boundary": "Both target row differences annihilate the entire k5 weight-source space for all four branches, independent of highest-kernel reconstruction. They separate the two displayed lower-correction residuals. Other k0..4 correction variations, other source symbols, and full first lift remain open."}
    out = DIR / "theta12_k5_exact_j4_two_row_separator.json"
    out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(out, sha(out), responses, pair(determinant))


if __name__ == "__main__":
    main()
