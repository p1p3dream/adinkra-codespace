#!/usr/bin/env python3
"""Bounded exact negative screen for the historical theta22 Weyl join."""

import hashlib
import json
import re
import struct
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "docs/11d-offshell-work/P06"
quartic_path = ROOT / "results/constrained_construction_weyl_quartic_source_v1/normal.json.bin"
preflight_path = ROOT / "results/constrained_construction_weyl_theta22_overlap_v2/preflight.json"
log_path = ROOT / "results/constrained_construction_weyl_theta22_overlap_v2/preflight.log"
lie_path = ROOT / "results/constrained_construction_weyl_quartic_lie_audit_v1/sealed_report.json"
variance_path = ROOT / "docs/constrained-construction-weyl-source-variance-impact-audit-20260913.md"
bridge_path = ROOT / "docs/constrained-construction-regular-cyclic-source-bridge-proof-20260913.md"
inventory_path = ROOT / "docs/constrained-construction-theta22-degree2-metric-finite-inventory-20260913.md"
inputs = [quartic_path, preflight_path, log_path, lie_path, variance_path, bridge_path, inventory_path]
quartic = quartic_path.read_bytes()
assert hashlib.sha256(quartic).hexdigest() == "54f8e5025a7defb1003bed790952a055ab272cbddc5172e8500185a2e209f6fa"
assert quartic[:8] == b"WEYL4S01"
count = 35960
offset = 112
masks = struct.unpack_from(f"<{count}I", quartic, offset)
coefficients = struct.unpack_from(f"<{count}q", quartic, offset + 4 * count)
source = [(mask, coefficient) for mask, coefficient in zip(masks, coefficients) if coefficient]
assert len(source) == 8
assert all(mask.bit_count() == 4 and mask & 65535 == 0 for mask, _ in source)
reflected = [(int(f"{mask:032b}"[::-1], 2), coefficient) for mask, coefficient in source]
assert all(mask.bit_count() == 4 and mask >> 16 == 0 for mask, _ in reflected)
assert sorted(mask for mask, _ in reflected) == [60, 90, 102, 105, 150, 153, 165, 195]

preflight = json.loads(preflight_path.read_text())
assert not preflight["passed"] and preflight["line_bad"] == 1
assert preflight["bad"] == preflight["word_bad"] == preflight["frame_bad"] == 0
assert preflight["nonzero_right_columns"] == 1 and preflight["source_terms"] == 1760
log = log_path.read_text()
pattern = re.compile(r"physical a=(\d+) P=(-?\d+),(-?\d+) h=(-?\d+),(-?\d+) first=(\d+)")
records = {int(a): ((int(pr), int(pi)), (int(hr), int(hi)), int(first))
           for a, pr, pi, hr, hi, first in pattern.findall(log)}
assert set(records) == {0, 1, 8}
assert records[0] == ((-720, 0), (1024, 0), 0)
assert records[1] == ((720, 0), (-1024, 0), 0)
assert records[8] == ((0, 720), (0, 1024), 0)
# The direct complex cross product between physical row 8 and the
# declared h=v2^2 line is nonzero, not a rounding or scale mismatch.
cross_imaginary = records[8][0][1] * records[0][1][0] - records[0][0][0] * records[8][1][1]
assert cross_imaginary == 1474560
lie = json.loads(lie_path.read_text())
assert lie["passed"]

report = {
    "schema": "p06-curvature-weyl-theta22-scalar-line-gate-v1",
    "passed": True,
    "historical_lower_coefficient_quartic_support": len(source),
    "historical_lower_coefficient_radical_count": 0,
    "historical_preflight_passed": False,
    "historical_physical_line_crossproduct_imaginary": cross_imaginary,
    "historical_covariance_result": "Intended Cartan and raising identities fail on the declared v2^2 polarization; the opposite-weight diagnostics vanish. The nonzero scalar overlap is not a Lorentz-covariant physical-line join.",
    "raised_coefficient_reflected_quartic_masks": sorted(mask for mask, _ in reflected),
    "raised_coefficient_radical_count": 4,
    "raised_coefficient_after_L_cubed_radical_degree": 7,
    "raised_coefficient_scalar_valuation": "at least s^2 relative to the primitive scalar image generator; it may vanish, and has no unit physical scalar for this particular theta22 Weyl channel",
    "theta22_Weyl_multiplicity": 1,
    "input_sha256": {str(path.relative_to(ROOT)): hashlib.sha256(path.read_bytes()).hexdigest() for path in inputs},
    "scope": "Bounded negative for the historical C Gamma3 theta22 Weyl source and its properly raised coefficient correction on the fixed null screen. It does not exclude other source grades, a different curvature-to-selector operator, compensators, or an off-shell action. The earlier failed preflight remains failed and is not sealed as a success.",
}
target = OUT / "actual-image-curvature-weyl-theta22-scalar-line-negative.json"
target.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
print(hashlib.sha256(target.read_bytes()).hexdigest())
