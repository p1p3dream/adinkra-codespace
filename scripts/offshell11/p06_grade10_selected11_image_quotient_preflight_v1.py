#!/usr/bin/env python3
"""Exact image quotient and source-guided representatives after two h14 rows."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade10_full38_post_h4_intersection import nullspace, rank


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
BINDER = BASE / "actual-image-curvature-fourform-grade10-h14-two-row-necessary-binder-v1.json"
BINDER_AUDIT = BASE / "actual-image-curvature-fourform-grade10-h14-two-row-necessary-independent-v1.json"
SOURCE = BASE / "actual-image-curvature-fourform-grade10-full38-stream-rank.json"
HEIGHTS = BASE / "actual-image-curvature-fourform-grade10-remaining-height-independent-inventory-v2.json"
H14 = BASE / "actual-image-curvature-fourform-grade10-h14-actual-source-jets-on-h12-kernel-v1.json"
OUT = BASE / "actual-image-curvature-fourform-grade10-selected11-image-quotient-preflight-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    paths = (BINDER, BINDER_AUDIT, SOURCE, HEIGHTS, H14)
    binder, audit, source, heights, h14 = [json.loads(path.read_text()) for path in paths]
    assert all(item["passed"] for item in (binder, audit, source, heights, h14))
    h12_indices = sorted({item["source_index"] for item in heights["h12_candidate_blocks"]})
    h14_indices = sorted({item["source_index"] for item in h14["active_h14_sources"]})
    branches = {}
    for sign in ("plus", "minus"):
        basis = [[Fraction(x) for x in vector]
                 for vector in binder["branches"][sign]["remaining_full38_source_basis"]]
        assert len(basis) == 11 and rank(basis, 38) == 11
        image = [[sum(Fraction(witness["row"][i]) * vector[i] for i in range(38))
                  for vector in basis]
                 for witness in source["branches"][sign]["image_witnesses"]]
        assert rank(image, 11) == 3
        kernel = nullspace(image, 11)
        assert len(kernel) == 8
        selected_columns = []
        selected_images = []
        candidates = []
        for j, vector in enumerate(basis):
            column = [row[j] for row in image]
            support12 = sum(vector[i] != 0 for i in h12_indices)
            support14 = sum(vector[i] != 0 for i in h14_indices)
            candidates.append((support12 + support14, support12, support14, j, column))
        for _, _, _, j, column in sorted(candidates):
            if rank(selected_images + [column], 3) > len(selected_images):
                selected_columns.append(j)
                selected_images.append(column)
                if len(selected_columns) == 3:
                    break
        assert len(selected_columns) == 3
        image_representatives = [basis[j] for j in selected_columns]
        assert rank(kernel + [[Fraction(int(j == k)) for k in range(11)]
                              for j in selected_columns], 11) == 11
        branches[sign] = {
            "nonnull_image_rank": 3,
            "nonnull_image_kernel_dimension": 8,
            "image_witness_rows_on_selected11": [[str(value) for value in row] for row in image],
            "image_kernel_coordinate_basis": [[str(value) for value in vector] for vector in kernel],
            "sparse_image_representative_basis_indices": selected_columns,
            "sparse_image_representative_full38_sources": [
                [[i, str(value)] for i, value in enumerate(vector) if value]
                for vector in image_representatives],
            "representative_h12_h14_formal_support_counts": [
                {"h12": sum(vector[i] != 0 for i in h12_indices),
                 "h14": sum(vector[i] != 0 for i in h14_indices)}
                for vector in image_representatives],
        }
    report = {
        "schema": "p06-grade10-selected11-image-quotient-preflight-v1",
        "passed": True,
        "branches": branches,
        "h12_source_indices": h12_indices,
        "h14_source_indices": h14_indices,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in paths},
        "scope": "Exact normalized-nonnull p=z Fhat image quotient on the independently certified selected11D source. Three image-bearing representatives are chosen for sparse h12/h14 source-guided target search; this is not a null selector row, ambient correction, or image-exclusion theorem.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
