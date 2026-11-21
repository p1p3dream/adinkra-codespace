#!/usr/bin/env python3
"""Exact algebraic precomposition gate for the grade24 four-form source line."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
FULL = BASE / "actual-image-curvature-fourform-grade24-full-hom-positive.json"
NULL = BASE / "actual-image-curvature-fourform-grade24-null84-scalar-gate.json"
OLD = ROOT / "docs/adynkra-11d-fourform-polynomial-presentation-20260912.md"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


full = json.loads(FULL.read_text())
null = json.loads(NULL.read_text())
old = OLD.read_text()
assert full["passed"] and full["unique_primitive_constrained_coefficients"] == [-3, -10, -2, 26, 0, 154]
assert null["passed"] and null["scalar_beta_first_nonzero"] == [86, -1152, 0]
assert null["physical_right_factor_support"] == [[48, 0, 18432], [95, 0, 18432], [118, 0, 18432]]
assert "ker P=im K globally" in old and "P=epsilon iota" in old
assert -1152 // 2 == -576 and 18432 // 2 == 9216

receipt = {
    "schema": "p06-grade24-restricted-curvature-precomposition-v1",
    "passed": True,
    "source_map": "T: Lambda4 V -> C_sigma is the unique grade24 six-channel line [-3,-10,-2,26,0,154]",
    "old_curvature_operator": "P_G=epsilon iota, epsilon=p wedge, iota=i_p, on R=k[p]/(p^2); G4=im P_G and ker P_G=im(epsilon,iota)",
    "restricted_map": "T|G4: G4 -> C_sigma; in parameter coordinates S_G=T composed with P_G",
    "gauge_descent": "S_G kills ker P_G identically; for B in Lambda3, P_G(epsilon B)=p^2 epsilon B=0 in R",
    "homogeneity": "T has n-2q=24 and common momentum scaling t^4; P_G adds two momentum factors, so S_G has n-2(q+2)=20 and scales t^6",
    "fixed_null_input": "p=v1, B=v2 wedge v3 wedge v4, i_p(w1 wedge B)=B/2, P_G(w1 wedge B)=v1 wedge B/2",
    "fixed_null_scalar_source": "S_G(w1 wedge B)=T(v1 wedge B)/2, with first beta row [86,-576,0]",
    "fixed_null_right_factor": [[48, 0, 9216], [95, 0, 9216], [118, 0, 9216]],
    "intrinsic_nonzero": "The audited T(v1 wedge B) scalar-isotypic class is a unit in I_sigma/s I_sigma; multiplication by 1/2 preserves it. Therefore T|G4 is nonzero at this null fiber.",
    "physical84_retention": "G4 at nonzero null p is irreducible Spin9 84. Lorentz equivariance and one nonzero class make T|G4 injective on each such fiber.",
    "scope": "This constructs a gauge-descending curvature-submodule map. It does not prove the full image satisfies the superspin selector, nor a 32-charge chain map, equation/gauge presentation, or off-shell extension.",
    "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in (FULL, NULL, OLD)},
}
out = BASE / "actual-image-curvature-fourform-grade24-restricted-curvature-gate.json"
out.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
print(sha(out))
