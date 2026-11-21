#!/usr/bin/env python3
"""Independent rank-three nonnull image witness after h8 and selected h10 rows."""

import hashlib
import json
from fractions import Fraction as Q
from pathlib import Path

from p06_grade10_h10_source_guided_independent_audit_v1 import kernel, rref

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
OUT = BASE / "actual-image-curvature-fourform-grade10-post-h8-h10-nonnull-image-independent-audit-v1.json"


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def rank(rows, n):
    return len(rref(rows, n)[1])


def det3(rows):
    a, b, c = rows[0]
    d, e, f = rows[1]
    g, h, i = rows[2]
    return a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)


def main():
    names = [
        "actual-image-curvature-fourform-grade10-post-h8-h10-nonnull-image-rank-v1.json",
        "actual-image-curvature-fourform-grade10-full38-stream-rank.json",
        "actual-image-curvature-fourform-grade10-full38-stream-independent-audit-v2.json",
        "actual-image-curvature-fourform-grade10-h8-five-row-necessary-binder-v1.json",
        "actual-image-curvature-fourform-grade10-h8-five-row-independent-binder-v1.json",
        "actual-image-curvature-fourform-grade10-h8-h10-joint-independent-audit-v1.json",
        "actual-image-curvature-fourform-grade10-h10-inherited-two-row-preflight-v1.json",
    ]
    paths = [BASE / n for n in names]
    producer, full, fullind, h8, h8ind, joint, h10 = [json.loads(p.read_text()) for p in paths]
    assert all(x["passed"] for x in (producer, full, fullind, h8, h8ind, joint, h10))
    target = [[Q(z) for z in row] for row in h10["two_by_five_inherited_raw_target_matrix"]]
    assert rank(target, 5) == 2
    result = {}
    for sign in ("plus", "minus"):
        assert full["branches"][sign]["constrained_longitudinal120_image_rank"] == 3
        records = full["branches"][sign]["image_witnesses"]
        assert [x["cell"] for x in records] == [77186, 84200, 892950]
        image = [[Q(z) for z in x["row"]] for x in records]
        assert len(image) == 3 and all(len(x) == 38 for x in image)
        basis = [[Q(z) for z in v] for v in h8["branches"][sign]["remaining_source_basis"]]
        assert len(basis) == 17 and rank(basis, 38) == 17
        image17 = [[sum(a * b for a, b in zip(row, v)) for v in basis] for row in image]
        assert rank(image17, 17) == 3
        constrained = [[v[i] for v in basis] for i in (4, 5, 6, 7, 22, 23, 32, 0)]
        assert rank(constrained, 17) == 5
        twelve = [[sum(c[j] * basis[j][i] for j in range(17)) for i in range(38)]
                  for c in kernel(constrained, 17)]
        assert len(twelve) == 12 and rank(twelve, 38) == 12
        inherited = (8, 9, 24, 33, 36)
        response = [[sum(z * v[i] for z, i in zip(row, inherited)) for v in twelve]
                    for row in target]
        assert rank(response, 12) == 2
        ten = [[sum(c[j] * twelve[j][i] for j in range(12)) for i in range(38)]
               for c in kernel(response, 12)]
        assert len(ten) == 10 and rank(ten, 38) == 10
        image10 = [[sum(a * b for a, b in zip(row, v)) for v in ten] for row in image]
        assert rank(image10, 10) == 3
        pivots = rref(image10, 10)[1]
        assert pivots == [0, 1, 4]
        minor = det3([[row[i] for i in pivots] for row in image10])
        assert str(minor) == producer["branches"][sign]["exact_image_minor"]
        result[sign] = {"full38_image_rank_upper_bound": 3,
                        "post_h8_source_dimension": 17,
                        "post_h8_image_rank": 3,
                        "h10_isolating_source_dimension": 12,
                        "two_row_kernel_source_dimension": 10,
                        "two_row_kernel_image_rank": 3,
                        "witness_minor": str(minor)}
    report = {
        "schema": "p06-grade10-post-h8-h10-nonnull-image-independent-audit-v1",
        "passed": True, "branches": result,
        "bindings": {str(path.relative_to(ROOT)): sha(path) for path in paths},
        "scope": "Independent exact Fraction replay of full38 three-row normalized nonnull Fhat witness on correction-clean h8 residual17 and a 10D subspace satisfying two selected h10 equations. Image rank3 persists in both branches. This is source-image information only, not a null-selector or full later-height statement.",
    }
    assert not OUT.exists()
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))


if __name__ == "__main__":
    main()
