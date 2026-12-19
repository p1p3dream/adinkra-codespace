#!/usr/bin/env python3
"""Independent rational audit of selected11 source-height quotients."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
NAMES = {
    "selected14": "actual-image-curvature-fourform-grade10-h12-row0-2-necessary-binder-v1.json",
    "selected11": "actual-image-curvature-fourform-grade10-h14-two-row-necessary-binder-v1.json",
    "selected11_audit": "actual-image-curvature-fourform-grade10-h14-two-row-necessary-independent-v1.json",
    "image": "actual-image-curvature-fourform-grade10-selected11-image-quotient-preflight-v1.json",
    "quotient": "actual-image-curvature-fourform-grade10-selected11-complementary-height-quotient-v1.json",
    "injectivity": "actual-image-curvature-fourform-grade10-selected11-actual-h12-h14-injectivity-v1.json",
    "prior_actual": "actual-image-curvature-fourform-grade10-h10-h12-h14-actual-jet-injectivity-independent-v1.json",
    "prior_line": "actual-image-curvature-fourform-grade10-h12-h14-common-jet-kernel-image-v1.json",
    "h10": "actual-image-curvature-fourform-grade10-h10-full17-row1-3-dual-v1.json",
    "h10_row_audit": "actual-image-curvature-fourform-grade10-h10-common-line-row1-3-dual-independent-v1.json",
    "h12_actual_audit": "actual-image-curvature-fourform-grade10-h12-selected14-split-witness-independent-v1.json",
    "h14_actual_audit": "actual-image-curvature-fourform-grade10-h14-all17-actual-jets-independent-v2.json",
}
OUT = BASE / "actual-image-curvature-fourform-grade10-selected11-height-quotient-independent-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def r(value):
    return Fraction(str(value))


def mat(rows):
    return [[r(x) for x in row] for row in rows]


def rank(rows, ncol):
    a = mat(rows)
    pivot = 0
    for col in range(ncol):
        hit = next((i for i in range(pivot, len(a)) if a[i][col]), None)
        if hit is None:
            continue
        a[pivot], a[hit] = a[hit], a[pivot]
        scale = a[pivot][col]
        a[pivot] = [x / scale for x in a[pivot]]
        for i in range(pivot + 1, len(a)):
            if a[i][col]:
                factor = a[i][col]
                a[i] = [x - factor * y for x, y in zip(a[i], a[pivot])]
        pivot += 1
        if pivot == len(a):
            break
    return pivot


def nullspace(rows, ncol):
    a = mat(rows)
    pivots = []
    for col in range(ncol):
        k = len(pivots)
        hit = next((i for i in range(k, len(a)) if a[i][col]), None)
        if hit is None:
            continue
        a[k], a[hit] = a[hit], a[k]
        scale = a[k][col]
        a[k] = [x / scale for x in a[k]]
        for i in range(len(a)):
            if i != k and a[i][col]:
                factor = a[i][col]
                a[i] = [x - factor * y for x, y in zip(a[i], a[k])]
        pivots.append(col)
        if len(pivots) == len(a):
            break
    out = []
    for col in range(ncol):
        if col not in pivots:
            v = [r(0)] * ncol
            v[col] = r(1)
            for k, p in enumerate(pivots):
                v[p] = -a[k][col]
            out.append(v)
    return out


def dot(a, b):
    return sum((x * y for x, y in zip(a, b)), r(0))


def solve_basis(basis, full):
    """Solve the overdetermined full-vector expansion in a row basis."""
    a = [[basis[j][i] for j in range(len(basis))] + [full[i]] for i in range(len(full))]
    pivots = []
    for col in range(len(basis)):
        k = len(pivots)
        hit = next((i for i in range(k, len(a)) if a[i][col]), None)
        assert hit is not None
        a[k], a[hit] = a[hit], a[k]
        scale = a[k][col]
        a[k] = [x / scale for x in a[k]]
        for i in range(len(a)):
            if i != k and a[i][col]:
                factor = a[i][col]
                a[i] = [x - factor * y for x, y in zip(a[i], a[k])]
        pivots.append(col)
    assert all(not any(row[:-1]) and row[-1] == 0 for row in a[len(basis):])
    return [a[i][-1] for i in range(len(basis))]


def main():
    assert not OUT.exists()
    paths = {key: BASE / name for key, name in NAMES.items()}
    docs = {key: json.loads(path.read_text()) for key, path in paths.items()}
    assert all(doc["passed"] for doc in docs.values())
    for key in ("quotient", "injectivity"):
        for path, digest in docs[key]["input_sha256"].items():
            assert sha(ROOT / path) == digest
    branches = {}
    for sign in ("plus", "minus"):
        prior = mat(docs["selected14"]["branches"][sign]["remaining_source_basis"])
        current = mat(docs["selected11"]["branches"][sign]["remaining_full38_source_basis"])
        line = mat([docs["prior_line"]["branches"][sign]["primitive_full38_source_line"]])
        assert len(prior) == 14 and all(len(v) == 38 for v in prior) and rank(prior, 38) == 14
        assert len(current) == 11 and all(len(v) == 38 for v in current) and rank(current, 38) == 11
        assert rank(prior + current, 38) == 14
        assert rank(prior + line, 38) == 14
        assert rank(current + line, 38) == 12
        h10 = mat([docs["h10"]["full38_raw_target_row"]])
        assert len(h10[0]) == 38
        assert all(dot(h10[0], v) == 0 for v in current)
        response = dot(h10[0], line[0])
        assert response and response == r(docs["injectivity"]["branches"][sign]["excluded_common_line_h10_raw_response"])
        assert response == r(docs["prior_actual"]["branches"][sign]["h10_full_pwb_response_on_remaining_line"])
        assert docs["prior_actual"]["branches"][sign]["actual_h12_split_jet_rank"] == 9
        assert docs["prior_actual"]["branches"][sign]["actual_h14_split_jet_rank_on_h12_kernel"] == 4
        assert docs["prior_line"]["branches"][sign]["common_h12_h14_jet_kernel_dimension"] == 1

        image = mat(docs["image"]["branches"][sign]["image_witness_rows_on_selected11"])
        assert len(image) == 3 and all(len(v) == 11 for v in image) and rank(image, 11) == 3
        idx = {h: docs["image"][f"h{h}_source_indices"] for h in (12, 14)}
        coord = {h: [[v[i] for v in current] for i in idx[h]] for h in (12, 14)}
        assert rank(coord[12], 11) == 9 and rank(coord[14], 11) == 5
        assert rank(coord[12] + coord[14], 11) == 11
        qbranch = docs["quotient"]["branches"][sign]
        findings = {}
        for invisible in (12, 14):
            visible = 26 - invisible
            kernel = nullspace(coord[invisible], 11)
            assert len(kernel) == 11 - rank(coord[invisible], 11)
            image_on_kernel = [[dot(row, vector) for vector in kernel] for row in image]
            q = qbranch[f"h{invisible}_invisible"]
            assert q["coordinate_rank"] == rank(coord[invisible], 11)
            assert q["coordinate_kernel_dimension"] == len(kernel)
            assert q["nonnull_fhat_rank_on_kernel"] == rank(image_on_kernel, len(kernel))
            assert q["opposite_visible_height"] == visible
            rep_values = []
            for rep in q["image_representatives"]:
                full = [r(0)] * 38
                for i, value in rep["full38_source_nonzero"]:
                    full[i] = r(value)
                # Invert source-basis coordinates instead of using producer kernel ordering.
                solution = solve_basis(current, full)
                assert all(dot(row, solution) == 0 for row in coord[invisible])
                assert [i for i in idx[visible] if full[i]] == rep["opposite_height_nonzero_source_indices"]
                values = [dot(row, solution) for row in image]
                assert [str(x) for x in values] == rep["nonnull_fhat_witness_values"]
                rep_values.append(values)
            assert rank(rep_values, 3) == rank(image_on_kernel, len(kernel))
            findings[f"h{invisible}_invisible"] = {
                "coordinate_rank": rank(coord[invisible], 11),
                "kernel_dimension": len(kernel),
                "image_rank_on_kernel": rank(image_on_kernel, len(kernel)),
                "representatives_checked": len(rep_values),
                "all_representatives_visible_at_opposite_height": all(
                    rep["opposite_height_nonzero_source_indices"] for rep in q["image_representatives"]
                ),
            }
        assert findings["h12_invisible"]["image_rank_on_kernel"] == 2
        assert findings["h14_invisible"]["image_rank_on_kernel"] == (3 if sign == "plus" else 2)
        # On prior14D actual h12+h14 joint kernel is precisely the line. Since selected11D
        # lies in the h10 row kernel and that line does not, its actual joint kernel is zero.
        assert docs["injectivity"]["branches"][sign]["actual_joint_h12_h14_source_jet_rank"] == 11
        assert docs["injectivity"]["branches"][sign]["actual_joint_source_jet_kernel_dimension"] == 0
        branches[sign] = {
            "selected_dimension": 11,
            "coordinate_ranks_h12_h14_joint": [rank(coord[12], 11), rank(coord[14], 11), rank(coord[12] + coord[14], 11)],
            "actual_joint_h12_h14_jet_rank": 11,
            "h10_response_on_excluded_prior_jet_line": str(response),
            "nonnull_fhat_image_rank": rank(image, 11),
            **findings,
        }
    report = {
        "schema": "p06-grade10-selected11-height-quotient-independent-v1",
        "passed": True,
        "branches": branches,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in paths.values()},
        "scope": "Exact independent rational source-coordinate quotient and inherited actual source-jet injectivity on selected11D. Prior independent physical h12/h14 jet and h10 row audits are bound. No target rank, ambient correction quotient, or selector claim.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
