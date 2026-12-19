#!/usr/bin/env python3
"""Independent exact assembly of all remaining scalar rows on 46D."""

import hashlib
import json
from fractions import Fraction as Q
from pathlib import Path

from direct_splitting_fourform330_theta10_j4_scalar_46d_independent_audit_v1 import rank, determinant

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
OUT = BASE / "theta10_remaining_scalar_46d_independent_audit_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def q(x):
    return Q(x[0], x[1])


def main():
    path = BASE / "theta10_remaining_scalar_46d.json"
    producer = json.loads(path.read_text())
    assert producer["passed"] and producer["missing_sectors"] == []
    source = json.loads((BASE / "theta10_j0123_lift_relation_basis.json").read_text())
    j3 = json.loads((BASE / "theta10_j3_scalar_46d_v1.json").read_text())
    j4 = json.loads((BASE / "theta10_j4_scalar_46d_v1.json").read_text())
    target = json.loads((BASE / "theta10_scalar_target_all17_physical_pivots.json").read_text())
    assert all(x["passed"] for x in (source, j3, j4, target))
    assert target["invariant_dimension"] == 17
    leading = [{int(i): q(z) for i, z in v} for v in producer["leading_source_vectors"]]
    assert producer["leading_source_vectors"] == j3["leading_source_vectors"] == j4["leading_source_vectors"]
    assert len(leading) == 46
    labels = [tuple(v) for v in source["source_labels"]]
    assert len(labels) == 650 and len(set(labels)) == 650
    assert rank([[v.get(i, Q(0)) for i in range(650)] for v in leading]) == 46
    bound = {str(path.relative_to(ROOT)): sha(path)}
    for filename in ("theta10_j0123_lift_relation_basis.json", "theta10_j3_scalar_46d_v1.json",
                     "theta10_j4_scalar_46d_v1.json", "theta10_scalar_target_all17_physical_pivots.json"):
        p = BASE / filename
        bound[str(p.relative_to(ROOT))] = sha(p)
    allrows = []
    grade_ranks = {}
    sectors = 0
    for grade in range(3, 9):
        count = target["by_radical_degree"][grade]["invariant_dimension"]
        rows = [[Q(0)] * 46 for _ in range(2 * count)]
        for k in range(grade, min(grade + 3, 11)):
            for ext, branch in (("36", "36"), ("84", "84p"), ("84", "84n"), ("126", "126")):
                relevant = any(labels[i][:3] == (k, ext, branch) for v in leading for i in v)
                if not relevant:
                    continue
                filename = f"theta10_scalar_all_j{grade}_k{k}_{branch}.json"
                p = BASE / filename
                data = json.loads(p.read_text())
                assert data["passed"] and data["radical_degree"] == k
                assert data["target_radical_degree"] == grade
                assert data["external_type"] == ext and data["physical_branch"] == branch
                lookup = dict(zip(data["copies"], data["scalar_coordinate_values_rational_pairs"]))
                assert len(lookup) == len(data["copies"])
                for col, vector in enumerate(leading):
                    for i, weight in vector.items():
                        if labels[i][:3] != (k, ext, branch):
                            continue
                        copy = labels[i][3]
                        assert copy in lookup
                        values = lookup[copy]
                        assert len(values) == count
                        for c, pair in enumerate(values):
                            rows[2 * c][col] += weight * q(pair[0])
                            rows[2 * c + 1][col] += weight * q(pair[1])
                bound[str(p.relative_to(ROOT))] = sha(p)
                sectors += 1
        saved = next(v for v in producer["by_radical_degree"] if v["radical_degree"] == grade)
        assert rows == [[q(z) for z in row] for row in saved["real_imag_rows_on_46"]]
        assert all(rows[i] == [Q(0)] * 46 for i in range(1, len(rows), 2))
        grade_ranks[str(grade)] = rank(rows)
        allrows.extend(rows)
    assert sectors == 67, sectors
    assert grade_ranks == producer["rank_by_grade"] == {"3": 2, "4": 5, "5": 2, "6": 2, "7": 1, "8": 1}
    assert rank(allrows) == producer["remaining_scalar_rank_on_46"] == 13
    r = producer["scalar_independent_row_indices"]
    c = producer["scalar_pivot_columns"]
    assert len(r) == len(c) == 13 and len(set(r)) == len(set(c)) == 13
    minor = determinant([[allrows[i][j] for j in c] for i in r])
    assert [minor.numerator, minor.denominator] == producer["scalar_rank_minor_determinant"]
    assert minor
    report = {
        "schema": "theta10-remaining-scalar-46d-independent-audit-v1", "passed": True,
        "source_dimension": 46, "sector_count": sectors, "rank_by_grade": grade_ranks,
        "combined_scalar_rank": 13, "minor": [minor.numerator, minor.denominator],
        "minor_rows": r, "minor_columns": c, "bindings": bound,
        "scope": "Independent all-67-relevant-sector rational assembly of the 13 scalar coordinate rows in grades j3 through j8 on the certified 46D j0..4 necessary first-lift kernel. Exact combined rank13 and 13x13 minor. Sector adjoint coefficients are hash-bound, not each regenerated by full physical transport. Later lift equations, C_sigma, Fhat and physical quotient remain open.",
    }
    assert not OUT.exists()
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))


if __name__ == "__main__":
    main()
