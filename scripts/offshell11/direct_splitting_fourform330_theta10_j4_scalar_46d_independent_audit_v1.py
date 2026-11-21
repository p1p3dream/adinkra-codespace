#!/usr/bin/env python3
"""Independent exact j4 scalar image on the certified 46D necessary space."""

import hashlib
import json
from fractions import Fraction as Q
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
OUT = BASE / "theta10_j4_scalar_46d_independent_audit_v1.json"


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def fraction(x):
    return Q(x[0], x[1])


def rank(rows):
    a = [list(row) for row in rows]
    if not a:
        return 0
    h = 0
    for j in range(len(a[0])):
        p = next((i for i in range(h, len(a)) if a[i][j]), None)
        if p is None:
            continue
        a[h], a[p] = a[p], a[h]
        pivot = a[h][j]
        a[h] = [v / pivot for v in a[h]]
        for i in range(h + 1, len(a)):
            if a[i][j]:
                c = a[i][j]
                a[i] = [x - c * y for x, y in zip(a[i], a[h])]
        h += 1
        if h == len(a):
            break
    return h


def determinant(a):
    a = [row[:] for row in a]
    ans = Q(1)
    for i in range(len(a)):
        p = next((j for j in range(i, len(a)) if a[j][i]), None)
        assert p is not None
        if p != i:
            a[i], a[p] = a[p], a[i]
            ans = -ans
        pivot = a[i][i]
        ans *= pivot
        for j in range(i + 1, len(a)):
            c = a[j][i] / pivot
            for k in range(i + 1, len(a)):
                a[j][k] -= c * a[i][k]
    return ans


def main():
    files = ["theta10_j4_scalar_46d_v1.json",
             "theta10_j3_scalar_46d_v1.json",
             "theta10_j0123_lift_relation_basis.json",
             "theta10_scalar_target_all17_physical_pivots.json"]
    docs = {n: json.loads((BASE / n).read_text()) for n in files}
    p, j3, lower, target = (docs[n] for n in files)
    assert all(x["passed"] for x in docs.values())
    assert p["leading_source_vectors"] == j3["leading_source_vectors"]
    leading = [{int(i): fraction(z) for i, z in vector} for vector in p["leading_source_vectors"]]
    assert len(leading) == 46
    labels = [tuple(x) for x in lower["source_labels"]]
    assert len(labels) == 650 and len(set(labels)) == 650
    assert rank([[v.get(i, Q(0)) for i in range(650)] for v in leading]) == 46
    assert target["invariant_dimension"] == 17
    t4 = target["by_radical_degree"][4]
    assert t4["invariant_dimension"] == 5
    sectors = {}
    bindings = {str((BASE / n).relative_to(ROOT)): sha(BASE / n) for n in files}
    for k in (4, 5, 6):
        for ext, branch in (("36", "36"), ("84", "84p"), ("84", "84n"), ("126", "126")):
            name = f"theta10_scalar_all_j4_k{k}_{branch}.json"
            path = BASE / name
            obj = json.loads(path.read_text())
            assert obj["passed"] and obj["radical_degree"] == k
            assert obj["target_radical_degree"] == 4
            assert obj["external_type"] == ext and obj["physical_branch"] == branch
            assert len(obj["copies"]) == len(set(obj["copies"])) == len(obj["scalar_coordinate_values_rational_pairs"])
            assert all(len(values) == 5 for values in obj["scalar_coordinate_values_rational_pairs"])
            sectors[(k, ext, branch)] = dict(zip(obj["copies"], obj["scalar_coordinate_values_rational_pairs"]))
            bindings[str(path.relative_to(ROOT))] = sha(path)
    rows = [[Q(0)] * 46 for _ in range(10)]
    hits = 0
    for col, source in enumerate(leading):
        for idx, weight in source.items():
            k, ext, branch, copy = labels[idx]
            if k not in (4, 5, 6):
                continue
            values = sectors[(k, ext, branch)][copy]
            hits += 1
            for c, pair in enumerate(values):
                rows[2 * c][col] += weight * fraction(pair[0])
                rows[2 * c + 1][col] += weight * fraction(pair[1])
    assert rows == [[fraction(x) for x in row] for row in p["scalar_real_imag_rows_on_46"]]
    assert all(rows[i] == [Q(0)] * 46 for i in (1, 3, 5, 7, 9))
    assert rank(rows) == 5
    minor = determinant([[rows[r][c] for c in range(13, 18)] for r in (0, 2, 4, 6, 8)])
    assert minor == Q(*p["rank_minor_determinant"])
    j3rows = [[fraction(x) for x in row] for row in j3["j3_scalar_real_imag_rows_on_46"]]
    assert rank(j3rows + rows) == 7
    assert minor + rows[0][13] != minor or rows[0][13] == 0
    report = {
        "schema": "theta10_j4_scalar_46d_independent_audit_v1", "passed": True,
        "leading_dimension": 46, "j4_scalar_target_dimension": 5,
        "j4_scalar_rank": 5, "j3_plus_j4_scalar_rank": 7,
        "minor_rows": [0, 2, 4, 6, 8], "minor_columns": [13, 14, 15, 16, 17],
        "minor": [minor.numerator, minor.denominator],
        "nonzero_source_sector_contributions": hits,
        "sector_receipts": 12, "bindings": bindings,
        "scope": "Independent exact 12-sector adjoint assembly of j4 scalar image on the certified 46D j0..4 necessary first-lift kernel, rank5, and joint j3+j4 rank7. Sector receipt coefficients are hash-bound, not regenerated by full physical transport. Higher lift equations, full scalar image, C_sigma and Fhat remain open.",
    }
    assert not OUT.exists()
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))


if __name__ == "__main__":
    main()
