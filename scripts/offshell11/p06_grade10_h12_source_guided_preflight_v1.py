#!/usr/bin/env python3
"""Exact grade-ten h12 source-guided coordinate preflight, not a selector gate."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade10_full38_post_h4_intersection import nullspace, rank


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
NAMES = [
    "actual-image-curvature-fourform-grade10-full38-source-manifest.json",
    "actual-image-curvature-fourform-grade10-full38-stream-rank.json",
    "actual-image-curvature-fourform-grade10-h8-five-row-necessary-binder-v1.json",
    "actual-image-curvature-fourform-grade10-h10-inherited-two-row-preflight-v1.json",
    "actual-image-curvature-fourform-grade14-h10-six-source-dual-target-preflight.json",
    "actual-image-curvature-fourform-grade14-q2-theta18-00010-copies.json",
]
OUT = BASE / "actual-image-curvature-fourform-grade10-h12-source-guided-preflight-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def data(name):
    return json.loads((BASE / name).read_text())


def fstr(x):
    return str(x.numerator) if x.denominator == 1 else f"{x.numerator}/{x.denominator}"


def combine(coef, rows):
    return [sum(coef[j] * rows[j][i] for j in range(len(rows))) for i in range(38)]


def main():
    manifest, src, h8, h10, g14, copies = [data(n) for n in NAMES]
    assert all(x["passed"] for x in (manifest, src, h8, h10, g14, copies))
    assert copies["geometric_equals_factor_times_copy2"] == -8
    assert [x["name"] for x in manifest["ordered_columns"]] == src["ordered_columns"]
    A = [16, 17, 18, 30, 35, 37]
    B = [1, 2, 3]
    C = [10, 11, 12, 13, 14, 15]
    D = [25, 26, 27, 28, 29, 34]
    candidates = []
    for i, col in enumerate(manifest["ordered_columns"]):
        q, theta, s = col["q"], col["theta_degree"], col["s_power"]
        d = 32 - theta
        n2 = 12 - q + 1 + d // 2
        assert d % 2 == 0
        if n2 % 2:
            continue
        n = n2 // 2
        j = (12 - n) // 2
        if 0 <= n <= 16 and 0 <= d - n <= 16 and n + 2 * j == 12 and j >= s:
            candidates.append({"index": i, "radical_degree": n, "s_order": j})
    assert [x["index"] for x in candidates] == sorted(A + B + C + D)
    assert len(candidates) == 21
    assert h10["inherited_g10_source_indices"] == [8, 9, 24, 33, 36]
    response = [[Fraction(x) for x in r] for r in h10["two_by_five_inherited_raw_target_matrix"]]
    branch = {}
    for sign in ("plus", "minus"):
        r17 = [[Fraction(x) for x in v] for v in h8["branches"][sign]["remaining_source_basis"]]
        assert len(r17) == 17 and rank(r17, 38) == 17
        h6_zero = nullspace([[v[i] for v in r17] for i in [4, 5, 6, 7, 22, 23, 32, 0]], 17)
        assert len(h6_zero) == 12
        r12 = [combine(c, r17) for c in h6_zero]
        h10_rows = [
            [sum(response[k][j] * v[i] for j, i in enumerate(h10["inherited_g10_source_indices"])) for v in r12]
            for k in range(2)
        ]
        r10 = [combine(c, r12) for c in nullspace(h10_rows, 12)]
        assert len(r10) == 10 and rank(r10, 38) == 10
        projection = [[v[x["index"]] for x in candidates] for v in r10]
        assert rank(projection, 21) == 10
        isolation_coeff = nullspace([[v[i] for v in r10] for i in B + C + D], 10)
        assert len(isolation_coeff) == 1
        line = combine(isolation_coeff[0], r10)
        assert any(line[i] for i in A)
        assert all(line[i] == 0 for i in B + C + D)
        fhat = [sum(Fraction(w["row"][i]) * line[i] for i in range(38)) for w in src["branches"][sign]["image_witnesses"]]
        assert any(fhat)
        rows = []
        for row in g14["rows"]:
            vals = [Fraction(row["source_values"][name]) for name in g14["source_names"]]
            # Grade-ten index 17 is CUDA copy 2; the grade-fourteen geometric
            # channel is exactly minus eight times that copy.
            vals[0] /= -8
            g10_values = [vals[1], vals[0], vals[2], vals[3], vals[4], vals[5]]
            value = sum(line[i] * g10_values[j] for j, i in enumerate(A))
            assert value == 0
            rows.append({"input": row["input"], "output": row["output"], "value": fstr(value)})
        branch[sign] = {
            "h10_satisfying_isolating_source_dimension": 10,
            "h12_candidate_coordinate_projection_rank": 10,
            "A_only_source_line_coordinates": [fstr(line[i]) for i in A],
            "A_only_line_nonnull_witness_values": [fstr(x) for x in fhat],
            "archived_inherited_target_rows": rows,
        }
    result = {
        "schema": "p06-grade10-h12-source-guided-preflight-v1",
        "passed": True,
        "input_sha256": {str(BASE.joinpath(n).relative_to(ROOT)): sha(BASE / n) for n in NAMES},
        "h12_candidate_count": len(candidates),
        "h12_candidates": candidates,
        "h12_source_groups": {"inherited_A": A, "primitive_q2_B": B, "primitive_q4_C": C, "higher_q6_q8_D": D},
        "branches": branch,
        "scope": "Exact source-coordinate preflight on an explicit 10D h10-satisfying subspace. The nonnull A-only line has zero response on four archived inherited target rows. No actual filtered h12 source jet, full target rank, ambient h11 correction, or selector conclusion is claimed.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
