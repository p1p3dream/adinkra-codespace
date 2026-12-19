#!/usr/bin/env python3
"""Bind the off-charge canary to the exact C and projected-image rowspaces."""
from __future__ import annotations

from fractions import Fraction
import hashlib
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
FIRST = P06 / "actual-image-curvature-fourform-grade10-full-charge-fhat-scope-independent-v1.json"
FINAL = P06 / "actual-image-curvature-fourform-grade10-selected11-all-image-factors-final-binder-v1.json"
SELECTED11 = P06 / "actual-image-curvature-fourform-grade10-h14-two-row-necessary-binder-v1.json"
STREAM = P06 / "actual-image-curvature-fourform-grade10-full38-stream-rank.json"
OUT = P06 / "actual-image-curvature-fourform-grade10-full-charge-fhat-scope-independent-v2.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    assert not OUT.exists()
    first, final, selected, stream = (json.loads(p.read_text()) for p in
                                      (FIRST, FINAL, SELECTED11, STREAM))
    assert all(d["passed"] for d in (first, final, selected, stream))
    result = {}
    for branch in ("plus", "minus"):
        coordinates = [Fraction(x) for x in final["branches"][branch]["source_kernel_basis"][0]]
        basis = [[Fraction(x) for x in row] for row in
                 selected["branches"][branch]["remaining_full38_source_basis"]]
        assert len(coordinates) == len(basis) == 11
        full = [sum(coordinates[i] * basis[i][j] for i in range(11)) for j in range(38)]
        assert [[j, str(x)] for j, x in enumerate(full) if x] == first["branches"][branch]["source_coefficients_full38_nonzero"]
        constraints = {}
        for name in ("C_witnesses", "image_witnesses"):
            rows = stream["branches"][branch][name]
            assert len(rows) == 3
            response = [sum(full[j] * Fraction(row["row"][j]) for j in range(38))
                        for row in rows]
            assert response == [0, 0, 0]
            constraints[name] = [str(x) for x in response]
        y = [Fraction(x) for x in first["branches"][branch]["unfiltered_Fhat_states6_9"]]
        assert y[0] == y[1] != 0
        constraints["off_charge_unfiltered_image"] = [str(x) for x in y]
        result[branch] = constraints
    receipt = {
        "schema": "p06-grade10-full-charge-fhat-scope-independent-v2",
        "passed": True,
        "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in
                         (FIRST, FINAL, SELECTED11, STREAM)},
        "branches": result,
        "scope": "The exact selected8 basis vector is annihilated by all three C witness rows "
                 "and all three charge-six projected Fhat image witness rows, while two "
                 "full unfiltered Fhat vacuum-to-charge-two cells are nonzero in each branch. "
                 "This disproves full-image-zero inference from the projected rank. The vector "
                 "satisfies the selected necessary gates, not a complete physical-null selector.",
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))


if __name__ == "__main__":
    main()
