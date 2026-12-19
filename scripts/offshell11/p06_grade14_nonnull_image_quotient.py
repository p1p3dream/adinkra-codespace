#!/usr/bin/env python3
"""Exact nonnull image quotient of the complete grade-14 constrained source."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

from p06_grade18_geometric_stream_rank import nullspace, rref

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
SOURCE = BASE / "actual-image-curvature-fourform-grade14-full20-rank.json"
OUT = BASE / "actual-image-curvature-fourform-grade14-nonnull-image-quotient.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    source = json.loads(SOURCE.read_text())
    assert source["passed"] and source["complete_grade14"]
    branches = {}
    for name in ("plus", "minus"):
        data = source["branches"][name]
        K = data["C_integer_kernel_basis"]
        rows = [entry["row"] for entry in data["image_witnesses"]]
        assert len(K) == 17 and len(rows) == 3
        A = [[sum(k[i] * w[i] for i in range(20)) for w in rows] for k in K]
        _, _ = rref(A, 3)
        pivots, _ = rref(list(zip(*A)), 17)
        assert pivots == [0, 1, 5]
        Z = nullspace(list(zip(*A)), 17)
        assert len(Z) == 14
        assert all(sum(z[i] * A[i][j] for i in range(17)) == 0
                   for z in Z for j in range(3))
        branches[name] = {
            "image_rank": 3,
            "image_basis_C_kernel_indices": pivots,
            "image_basis_C_kernel_vectors": [K[i] for i in pivots],
            "zero_nonnull_image_kernel_dim": 14,
            "zero_nonnull_image_coefficients_in_C_kernel_basis": Z,
            "image_witnesses": data["image_witnesses"],
        }
    receipt = {
        "schema": "p06-grade14-nonnull-image-quotient-v1",
        "passed": True,
        "source_rank_receipt_sha256": sha(SOURCE),
        "branches": branches,
        "scope": "Exact nonnull p=z longitudinal120 Fhat image quotient only. The 14-dimensional nonnull-image-zero source subspace is retained for intrinsic null jets and selector testing; it is not discarded or asserted null on the physical fiber.",
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
