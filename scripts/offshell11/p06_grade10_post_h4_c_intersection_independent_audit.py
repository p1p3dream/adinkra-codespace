#!/usr/bin/env python3
"""Exact independent C-kernel intersection with the first three height gates."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
FILES = {
    "rank": P06 / "actual-image-curvature-fourform-grade10-full38-stream-rank.json",
    "source": P06 / "actual-image-curvature-fourform-grade10-full38-source-manifest.json",
    "h0": P06 / "actual-image-curvature-fourform-grade10-q6-theta22-40010-h0-selector-gate.json",
    "h2": P06 / "actual-image-curvature-fourform-grade10-h2-complete-four-source-necessary-gate-v2.json",
    "h4": P06 / "actual-image-curvature-fourform-grade10-h4-eleven-source-dual-target-preflight.json",
    "h4_binder": P06 / "actual-image-curvature-fourform-grade10-h4-five-row-combined-binder-v2.json",
    "independent_rank": P06 / "actual-image-curvature-fourform-grade10-full38-stream-independent-audit-v2.json",
}
OUT = P06 / "actual-image-curvature-fourform-grade10-post-h4-c-intersection-independent-audit-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rank(rows):
    a = [[Fraction(x) for x in row] for row in rows]
    if not a:
        return 0
    r = 0
    for col in range(len(a[0])):
        p = next((i for i in range(r, len(a)) if a[i][col]), None)
        if p is None:
            continue
        a[r], a[p] = a[p], a[r]
        z = a[r][col]
        for j in range(col, len(a[0])):
            a[r][j] /= z
        for i in range(r + 1, len(a)):
            z = a[i][col]
            if z:
                for j in range(col, len(a[0])):
                    a[i][j] -= z * a[r][j]
        r += 1
    return r


def main():
    d = {key: json.loads(path.read_text()) for key, path in FILES.items()}
    assert all(x["passed"] for x in d.values())
    names = [x["name"] for x in d["source"]["ordered_columns"]]
    assert len(names) == len(set(names)) == 38
    index = {name: i for i, name in enumerate(names)}
    h0_name = "q6-theta22-40010-s0-copy1"
    h0 = [0] * 38
    h0[index[h0_name]] = d["h0"]["full_Fhat_T_right_Q_row"]["value"]
    h2_names = [
        "q5-theta20-30010-s0-copy1", "q5-theta20-30010-s0-copy2",
        "q5-theta20-40100-s0-copy1", "q7-theta24-30010-s1-copy1",
    ]
    h2 = []
    for entry in d["h2"]["selected_rows"]:
        row = [0] * 38
        for name, value in zip(h2_names, entry["four_source_target_values"]):
            row[index[name]] = value
        h2.append(row)
    h4_names = [
        *(f"q4-theta18-20010-s0-copy{i}" for i in range(1, 5)),
        *(f"q4-theta18-30100-s0-copy{i}" for i in range(1, 3)),
        *(f"q6-theta22-20010-s1-copy{i}" for i in range(1, 4)),
        "q6-theta22-30100-s1-copy1", "q8-theta26-20010-s2-copy1",
    ]
    h4 = []
    for entry in d["h4"]["rows"]:
        values = [entry["source_values"][name] for name in d["h4"]["source_names"]]
        row = [0] * 38
        for name, value in zip(h4_names, values):
            row[index[name]] = value
        h4.append(row)
    constraints = [h0] + h2 + h4
    assert len(constraints) == 10 and rank(constraints) == 10
    branches = {}
    for branch in ("plus", "minus"):
        kernel = d["rank"]["branches"][branch]["C_integer_kernel_basis"]
        assert len(kernel) == 35 and all(len(x) == 38 for x in kernel)
        assert rank(kernel) == 35
        projected = [[sum(x * y for x, y in zip(row, v)) for v in kernel]
                     for row in constraints]
        projected_rank = rank(projected)
        assert projected_rank == 10
        assert 35 - projected_rank == 25
        branches[branch] = {
            "C_kernel_dimension": 35,
            "first_h0_h2_h4_relation_rank_on_C_kernel": projected_rank,
            "post_h4_constrained_dimension": 25,
        }
    out = {
        "schema": "p06-grade10-post-h4-c-intersection-independent-audit-v1",
        "passed": True,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in FILES.values()},
        "constraint_supports": {
            "h0": [index[h0_name]],
            "h2": [index[name] for name in h2_names],
            "h4": [index[name] for name in h4_names],
        },
        "branches": branches,
        "scope": "Exact intersection of complete38 nonnull C kernel with previously independently checked first-height h0, h2 and h4 necessary rows. Source-only dimension bound, not a null selector or later-height result.",
    }
    assert not OUT.exists()
    OUT.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
