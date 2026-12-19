#!/usr/bin/env python3
"""Old four-form gauge-relation obstruction for the grade24 source line."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
FULL = BASE / "actual-image-curvature-fourform-grade24-full-hom-positive.json"
NULL = BASE / "actual-image-curvature-fourform-grade24-null84-scalar-gate.json"
OLD = ROOT / "docs/adynkra-11d-fourform-polynomial-presentation-20260912.md"
TYPE1 = ROOT / "docs/constrained-construction-physical-socle-actual-two-constraint-bridge-20260913.md"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


full = json.loads(FULL.read_text())
null = json.loads(NULL.read_text())
old = OLD.read_text()
type1 = TYPE1.read_text()
assert full["passed"] and full["unique_primitive_constrained_coefficients"] == [-3, -10, -2, 26, 0, 154]
assert null["passed"] and null["scalar_beta_first_nonzero"] == [86, -1152, 0]
assert null["physical_right_factor_support"] == [[48, 0, 18432], [95, 0, 18432], [118, 0, 18432]]
assert "K=(epsilon,iota)" in old and "P=epsilon iota" in old and "ker P=im K globally" in old
assert "(M_Csigma)_type1=M_type1" not in type1  # This exact equality is in the selector theorem, not this bridge.
assert "The actual scalar generator m=F b belongs to M_Csigma" in type1

receipt = {
    "schema": "p06-curvature-fourform-grade24-old-gauge-relation-obstruction-v1",
    "passed": True,
    "old_fourform_presentation": "P_G=epsilon iota on R tensor Lambda4(V), with R=k[p]/(s), epsilon=p wedge, iota=i_p, and ker P_G=im(epsilon,iota)",
    "tested_relation": "A(s)=p(s) wedge B, B=v2 wedge v3 wedge v4, p(s)=v1+s w1; A(0)=p(0) wedge B belongs to im epsilon and P_G(A(0))=0",
    "relation_identity": "epsilon iota epsilon B=epsilon(s B-epsilon iota B)=s epsilon B; hence zero modulo s without a frame-specific inference",
    "new_map": "Unique constrained grade24 unrestricted A330 source line with coefficients [-3,-10,-2,26,0,154]",
    "nonvanishing_intrinsic_image": "The exact filtered scalar beta component of Fhat(K(A(s))) has a unit at intrinsic order s^0, represented in the ambient scalar image at s^3. Its physical right factor has support [48,95,118] entirely in the 84 band. No s*q1 or s*q2 term can cancel that scalar coefficient by the saved N-degree filtration.",
    "verdict": "The direct grade24 parameter map T(A) does not annihilate an old four-form gauge relation in I_sigma/sI_sigma and cannot factor through P_G. This does not exclude the restricted map T|G4, equivalently T composed with P_G on parameters.",
    "bounded_completeness": "The six-channel Lorentz Hom screen gives a unique constrained source line. There is no same-grade unrestricted A330 polynomial correction inside this Hom family that restores old gauge descent while retaining a nonzero map.",
    "scope": "Only direct T(A) from this homogeneous grade24 unrestricted four-form source family and the old on-shell K_G relation. T restricted to G4=im P_G is a distinct positive curvature-submodule map. No full selector or Q-chain-map claim.",
    "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in (FULL, NULL, OLD, TYPE1)},
}
path = BASE / "actual-image-curvature-fourform-grade24-old-gauge-obstruction.json"
path.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
print(sha(path))
