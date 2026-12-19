#!/usr/bin/env python3
"""Exact highest canary and valuation preflight for metric grade-16 repairs."""

import hashlib
import json
import struct
from pathlib import Path

from p06_psi_gamma_traceless_highest import WEIGHTS, source_step


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "docs/11d-offshell-work/P06"
source_path = ROOT / "results/scalar_polynomial_graviton_descendants_v1/device.json.bin"
theorem_path = ROOT / "docs/constrained-construction-polynomial-metric-retention-finite-no-go-proof-20260913.md"
transfer_path = ROOT / "docs/constrained-construction-two-constraint-image-nonsplit-socle-proof-20261031.md"
parity_path = ROOT / "docs/constrained-construction-intrinsic-socle-graviton-retention-audit-20260913.md"
validation_path = ROOT / "results/scalar_polynomial_graviton_descendants_v1/validation_report.json"
level18_path = ROOT / "results/adynkra_11d_level18_momentum_validation.json"
inputs = [source_path, theorem_path, transfer_path, parity_path, validation_path, level18_path]
level18 = json.loads(level18_path.read_text())["level18"]
assert level18["full_level18_kernel_inventory_complete"] and level18["passed"]
labels18 = {kernel["dynkin_label"] for kernel in level18["kernels"]}
assert len(labels18) == 16 and not labels18.intersection({"10000", "30000", "11000"})
blob = source_path.read_bytes()
assert hashlib.sha256(blob).hexdigest() == "fe4f50543115ff9ff8ae10903c6411c06cf5bb7a6aa44141b4969b4bcc9ac6d9"
assert blob[:8] == b"SCPGRAV1"
stage, n, *weight = struct.unpack_from("<2I5i", blob, 8)
assert stage == 0 and n == 353120 and weight == [4, 0, 0, 0, 0]
masks = struct.unpack_from(f"<{n}I", blob, 36)
values = struct.unpack_from(f"<{n}q", blob, 36 + 4 * n)
highest = {mask: value for mask, value in zip(masks, values) if value}
assert len(highest) == 293816

# In Sym^2_0 V, F_1^2(v1^2)=2 v2^2. The saved equivariant source map
# transports the same lowering identity into theta16.
first_lowering = source_step(highest, 0)
transverse = source_step(first_lowering, 0)
assert len(first_lowering) == 461792 and len(transverse) == 293816
assert all(mask.bit_count() == 16 and (mask & 65535).bit_count() == 8
           for mask in transverse)
assert all(tuple(sum(WEIGHTS[index][axis] for index in range(32) if mask >> index & 1)
                 for axis in range(5)) == (0, 4, 0, 0, 0)
           for mask in transverse)
raising = {f"Spin9_root_{root}": len(source_step(transverse, root, True))
           for root in range(1, 5)}
assert all(value == 0 for value in raising.values())
first = min(transverse)
assert (first, transverse[first]) == (16728000, -320)
mutated = dict(transverse)
mutated[first] += 1
mutation = {f"Spin9_root_{root}": len(source_step(mutated, root, True))
            for root in range(1, 5)}
assert any(value > 0 for value in mutation.values())

# Homogeneous source grade16 means theta n=16+2d. Consequently the
# initial radical degree is 8 at every admissible momentum degree.
grades = []
for degree in range(9):
    theta = 16 + 2 * degree
    assert theta <= 32
    initial_radical = (32 - theta) // 2 + degree
    assert initial_radical == 8
    grades.append({"momentum_degree": degree, "theta_level": theta,
                   "initial_radical_degree": initial_radical})

report = {
    "schema": "p06-metric-grade16-null-repair-preflight-v1",
    "passed": True,
    "domain": "unrestricted tracefree metric H=20000, polynomial Lorentz-equivariant homogeneous source grade16",
    "grade_channels": grades,
    "first_possible_derivative_correction": "q1 theta18 Hom is absent by the complete 16-irrep level18 inventory: V tensor H=10000+30000+11000, and none occurs. q2 theta20 is the first derivative degree not removed by that character test",
    "level18_distinct_labels": sorted(labels18),
    "highest_input": "F_1^2(v1^2)=2 v2^2, the transverse Spin9 44 highest at null p=v1",
    "highest_source_support": len(transverse),
    "highest_source_first_mask_coefficient": [first, transverse[first]],
    "highest_source_max_abs": max(abs(value) for value in transverse.values()),
    "radical_occupation_all_terms": 8,
    "active_occupation_all_terms": 8,
    "Spin9_raising_residual_support": raising,
    "mutation_first_coefficient_plus_one_raising_support": mutation,
    "valuation_consequence": "For any polynomial grade16 correction, N0=8. Direct unit scalar projection is parity-forbidden; after one radical charge or null rotation the scalar contribution has valuation at least s^3, and further stabilizer letters cannot lower it. The finite no-go theorem excludes all q, not just the displayed q<=8 arithmetic.",
    "constrained_transfer": "The complete scalar isotypic lattices of I_sigma and the full image I are equal over the null DVR, so a unit physical scalar class in I_sigma would remain unit in I. The full-parent finite no-go therefore excludes a grade16 polynomial metric repair into C_sigma.",
    "input_sha256": {str(path.relative_to(ROOT)): hashlib.sha256(path.read_bytes()).hexdigest() for path in inputs},
    "scope": "Exact highest-vector canary plus analytic theorem transfer. No new GPU image calculation. Excludes polynomial Lorentz-equivariant homogeneous grade16 repair from unrestricted H65 into this C_sigma source that would generate the existing intrinsic physical socle. It does not exclude transverse-only/on-shell inputs, compensators, a changed parent, equation kernels, or nonlocal lifts.",
}
target = OUT / "actual-image-metric-grade16-null-repair-no-go.json"
target.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
print(hashlib.sha256(target.read_bytes()).hexdigest())
