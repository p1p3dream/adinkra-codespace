#!/usr/bin/env python3
"""Exact intersection of regular-G4 descent with sealed grade24/26 C_sigma kernels."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
KOSZUL = P06 / "actual-image-curvature-fourform-koszul-finite-presentation.json"
G24 = P06 / "actual-image-curvature-fourform-grade24-full-hom-positive.json"
G24_AUDIT = P06 / "actual-image-curvature-fourform-grade24-full-independent-audit.json"
G24_TRANSVERSE = P06 / "actual-image-curvature-fourform-grade24-transverse-join.json"
G26 = P06 / "actual-image-curvature-fourform-grade26-full-hom-no-go.json"
G26_AUDIT = P06 / "actual-image-curvature-fourform-grade26-full-hom-independent-audit.json"
OUT = P06 / "actual-image-curvature-fourform-grade24-26-regular-constrained-closure.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    koszul, g24, a24, t24, g26, a26 = [json.loads(p.read_text()) for p in
                                      (KOSZUL, G24, G24_AUDIT, G24_TRANSVERSE, G26, G26_AUDIT)]
    assert all(x["passed"] for x in (koszul, g24, a24, t24, g26, a26))
    assert koszul["grade_controls"]["24"]["regular_descent"] == 3
    assert koszul["grade_controls"]["26"]["regular_descent"] == 2
    assert g24["complete_hom_dimensions_by_q"] == [1, 1, 3, 1, 0]
    assert g24["unique_primitive_constrained_coefficients"] == [-3, -10, -2, 26, 0, 154]
    assert g24["column_order"][0] == "q0 theta24 00010"
    assert a24["unique_primitive_coefficients"] == [-3, -10, -2, 26, 0, 154]
    # The q0 map is a nonzero equivariant embedding of the irreducible
    # Spin11 four-form into theta24. At p=z it is nonzero on every
    # transverse nonzero A in ker i_p; no other channel enters theta24.
    assert t24["complete_transverse_channels"][0] == "q0 theta24 00010"
    assert g26["C_plus_determinant"] == -11578858536960000
    assert g26["C_minus_determinant"] == 11578858536960000
    assert a26["passed"]
    receipt = {
        "schema": "p06-grade24-26-regular-G4-constrained-closure-v1",
        "passed": True,
        "grade24": {
            "Hom_dimension": 6, "regular_descending_dimension": 3,
            "C_plus_C_minus_kernel_dimension": 1,
            "C_kernel_primitive_vector": [-3, -10, -2, 26, 0, 154],
            "q0_obstruction": "The unique q0 theta24 00010 embedding is nonzero on the generic-nonnull transverse Spin10 210 in ker i_p. Source-level relation descent requires its coefficient zero, but the only C_sigma line has coefficient -3. Therefore D4 intersect C_sigma=0 in this grade for both branches.",
        },
        "grade26": {
            "Hom_dimension": 4, "regular_descending_dimension": 2,
            "C_plus_C_minus_kernel_dimension": 0,
            "C_rank_witness_determinants": [-11578858536960000, 11578858536960000],
            "inference": "The full unrestricted Hom has zero C_sigma kernel, hence its regular-descending submodule also has zero C_sigma kernel.",
        },
        "scope": "Complete strict source-level regular-G4 constrained-map exclusion in homogeneous grades24 and26. Does not exclude image-only Fhat descent, mixed grades, other grades, compensators, or off-shell architecture.",
        "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in
                         (KOSZUL, G24, G24_AUDIT, G24_TRANSVERSE, G26, G26_AUDIT)},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
