#!/usr/bin/env python3
"""Seal the q2 spinor source test and its q1 trace nonspan witness."""

import hashlib
import json
from pathlib import Path


root = Path(__file__).resolve().parents[2]
base = root / "docs/11d-offshell-work/P06"
run = base / "psi-q2-theta21-spinor-membership-v1"
q1 = json.loads((base / "psi-q1-spinor-alternating-membership-v1/normal.json").read_text())
modes = {name: json.loads((run / f"{name}.json").read_text()) for name in ("normal", "replay", "memcheck", "synccheck")}
normal = modes["normal"]
assert all(report == normal for report in modes.values())
assert normal["schema"] == "p06-psi-q2-theta21-source-membership-v1"
assert normal["passed"] and normal["matrix_cells"] == normal["matrix_checks"] == 2400846
assert normal["membership_nonzero"] == [2, 2, 58368]
assert normal["membership_first_cell"] == q1["membership_first_cell"]
assert normal["image_nonzero"] == q1["image_nonzero"] == 360
minor = (q1["membership_first_value"][0] * normal["membership_first_value"][2]
         - q1["membership_first_value"][2] * normal["membership_first_value"][0])
assert minor == 1566556992000
for mode in ("memcheck", "synccheck"):
    assert "ERROR SUMMARY: 0 errors" in (run / f"{mode}.log").read_text()

inputs = [
    root / "cuda/p06_psi_q2_theta21_source_membership_v1.cu",
    root / "cuda/primitive_scalar_pbw_rectangular_v1.cuh",
    root / "results/primitive_scalar_pbw_v2/device.json.bin",
    root / "results/momentum_quartic_scalar_spectrum_v1/device.json.bin",
    base / "actual-image-psi-q2-theta21-spinor-highest.bin",
    base / "psi-q1-spinor-alternating-membership-v1/normal.json",
]
inputs += [run / f"{mode}.json" for mode in modes]
inputs += [run / f"{mode}.log" for mode in ("memcheck", "synccheck")]
seal = {
    "schema": "p06-psi-q2-theta21-spinor-membership-seal-v1",
    "passed": True,
    "q1_q2_M_plus_N_old_minor": minor,
    "q1_first_residual_values": q1["membership_first_value"],
    "q2_first_residual_values": normal["membership_first_value"],
    "q2_membership_nonzero": normal["membership_nonzero"],
    "q2_Fhat_nonzero": normal["image_nonzero"],
    "input_sha256": {str(path.relative_to(root)): hashlib.sha256(path.read_bytes()).hexdigest() for path in inputs},
    "scope": "At p=z the two specified q1 L9 and q2 L10 spinor highest source directions have independent M_plus/N_old residuals. No full q2 Hom exclusion or null physical retention claim.",
}
target = run / "seal.json"
target.write_text(json.dumps(seal, indent=2, sort_keys=True) + "\n")
print(hashlib.sha256(target.read_bytes()).hexdigest())
