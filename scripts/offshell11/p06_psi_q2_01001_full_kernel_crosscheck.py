#!/usr/bin/env python3
"""Compare the direct theta21 01001 raising kernel with the Lefschetz lift."""

import hashlib
import json
import struct
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
from generate_level18_direct_kernels import half_groups, highest, weight_basis

BASE = ROOT / "docs/11d-offshell-work/P06"
KERNEL = ROOT / "data/eleven_dimensional_spinor_bridge/level21_01001_highest_weight_kernel_1.i16le"
LEFSCHETZ = BASE / "actual-image-psi-q2-theta21-01001-lefschetz-highest.bin"
KERNEL_RECEIPT = BASE / "actual-image-psi-q2-theta21-01001-kernels.json"
L_RECEIPT = BASE / "actual-image-psi-q2-theta21-inert-lefschetz-seeds.json"

left, right = half_groups(0), half_groups(16)
masks = weight_basis(21, highest("01001"), left, right)
blob = KERNEL.read_bytes()
assert len(blob) == 2 * len(masks)
kernel = {mask: coeff for mask, coeff in zip(masks, struct.unpack(f"<{len(masks)}h", blob)) if coeff}

blob = LEFSCHETZ.read_bytes()
assert blob[:8] == b"P06PSGH1"
count = struct.unpack_from("<I", blob, 8)[0]
assert len(blob) == 12 + 12 * count
lift = dict(struct.unpack_from("<Iq", blob, 12 + 12 * i) for i in range(count))
assert kernel.keys() == lift.keys() and len(kernel) == 2860
scale = Fraction(lift[next(iter(kernel))], kernel[next(iter(kernel))])
assert scale == -72
assert all(Fraction(lift[mask], kernel[mask]) == scale for mask in kernel)
mutant = dict(lift)
mutant[next(iter(mutant))] += 1
assert any(Fraction(mutant[mask], kernel[mask]) != scale for mask in kernel)

direct = json.loads(KERNEL_RECEIPT.read_text())
lefschetz = json.loads(L_RECEIPT.read_text())
assert direct["rank"] == 65219 and direct["nullity"] == 1
assert direct["outputs"][0]["sha256"] == hashlib.sha256(KERNEL.read_bytes()).hexdigest()
assert lefschetz["theta21_01001_output"]["sha256"] == hashlib.sha256(LEFSCHETZ.read_bytes()).hexdigest()
report = {
    "schema": "p06-psi-q2-01001-full-kernel-crosscheck-v1",
    "passed": True,
    "direct_rank": 65219,
    "direct_nullity": 1,
    "source_columns": len(masks),
    "shared_support": len(kernel),
    "lefschetz_to_direct_scale": str(scale),
    "all_supported_coefficients_checked": True,
    "one_coefficient_mutation_detected": True,
    "input_sha256": {str(path.relative_to(ROOT)): hashlib.sha256(path.read_bytes()).hexdigest()
                     for path in (KERNEL, LEFSCHETZ, KERNEL_RECEIPT, L_RECEIPT)},
    "scope": "Independent full-weight-space raising kernel agrees exactly with the previously used Lefschetz highest seed. This validates that source copy, not the full q2 field map or off-shell closure.",
}
out = BASE / "actual-image-psi-q2-01001-full-kernel-crosscheck.json"
out.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
print(out, hashlib.sha256(out.read_bytes()).hexdigest())
