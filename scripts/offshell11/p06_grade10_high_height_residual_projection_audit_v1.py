#!/usr/bin/env python3
"""Audit high-height candidate coordinate survival on the certified h8 plane."""

import hashlib
import json
from fractions import Fraction as Q
from pathlib import Path

from p06_grade10_h10_source_guided_independent_audit_v1 import rref

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
OUT = BASE / "actual-image-curvature-fourform-grade10-high-height-residual-projection-audit-v1.json"


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    paths = [BASE / n for n in (
        "actual-image-curvature-fourform-grade10-remaining-height-independent-inventory-v1.json",
        "actual-image-curvature-fourform-grade10-h8-five-row-necessary-binder-v1.json",
        "actual-image-curvature-fourform-grade10-h8-five-row-independent-binder-v1.json")]
    inventory, binder, independent = [json.loads(p.read_text()) for p in paths]
    assert all(x["passed"] for x in (inventory, binder, independent))
    manifest = json.loads((BASE / "actual-image-curvature-fourform-grade10-full38-source-manifest.json").read_text())
    blocks = {}
    for index, source in enumerate(manifest["ordered_columns"]):
        q, d, s = source["q"], source["formal_degree"], source["s_power"]
        for n in range(17):
            num = q - 1 + n - d // 2
            if num % 2 or num // 2 < s:
                continue
            h = n + num
            blocks.setdefault(h, []).append(index)
    result = {}
    for sign in ("plus", "minus"):
        basis = [[Q(z) for z in row] for row in binder["branches"][sign]["remaining_source_basis"]]
        assert len(basis) == 17
        grades = {}
        for h in range(28, 41, 2):
            ids = blocks[h]
            matrix = [[v[i] for i in ids] for v in basis]
            grades[str(h)] = {"generic_block_count": len(ids),
                              "source_indices": ids,
                              "coordinate_projection_rank": len(rref(matrix, len(ids))[1])}
            assert grades[str(h)]["generic_block_count"] == inventory["generic_block_count_by_height"][str(h)]
        assert [grades[str(h)]["coordinate_projection_rank"] for h in range(28, 41, 2)] == [10, 3, 8, 2, 3, 1, 1]
        result[sign] = grades
    report = {
        "schema": "p06-grade10-high-height-residual-projection-audit-v1",
        "passed": True, "branches": result,
        "bindings": {str(p.relative_to(ROOT)): sha(p) for p in paths},
        "scope": "Source-coordinate arithmetic only. Generic blocks through h40 remain represented on the certified correction-clean h8 residual17; in particular h40 source index37 has nonzero coordinate projection in both branches. This disproves any h26 stopping argument based solely on first-height or source coefficients. Actual filtered jets or target maps at high height may still vanish and are not tested here.",
    }
    assert not OUT.exists()
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))


if __name__ == "__main__":
    main()
