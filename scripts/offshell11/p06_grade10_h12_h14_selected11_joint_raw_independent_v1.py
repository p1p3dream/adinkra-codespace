#!/usr/bin/env python3
"""Bind independently reconstructed all-charge h12 and h14 joint determinants."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
H12 = BASE / "actual-image-curvature-fourform-grade10-h12-selected11-input0-global-rank-independent-v1.json"
H14 = BASE / "actual-image-curvature-fourform-grade10-h14-selected11-global-raw-rank-independent-v1.json"
PRODUCER = BASE / "actual-image-curvature-fourform-grade10-h12-h14-selected11-joint-raw-injectivity-v1.json"
OUT = BASE / "actual-image-curvature-fourform-grade10-h12-h14-selected11-joint-raw-independent-v1.json"


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def main():
    assert not OUT.exists()
    h12, h14, producer = [json.loads(path.read_text()) for path in (H12, H14, PRODUCER)]
    assert all(item["passed"] for item in (h12, h14, producer))
    for name, digest in producer["input_sha256"].items():
        assert sha(ROOT / name) == digest
    assert h12["all_output_charges_replayed"] and h12["all_output_union_count"] == 188
    assert h12["input0_channel_rank"] == 9 and len(h12["source_pivot_indices"]) == 9
    assert h14["branches"]["plus"]["global_raw_rank"] == 2
    assert h14["branches"]["minus"]["global_raw_rank"] == 2
    assert producer["h12_literal_rows"] == [[0, state] for state in
        [2, 296, 386, 872, 920, 962, 1976, 2018, 32771]]
    assert producer["h14_literal_rows"] == [[0, 296], [2452, 5259]]
    branches = {}
    for sign in ("plus", "minus"):
        rational = Fraction(h12["branches"][sign]["joint_11x11_minor"])
        assert rational
        denominators = [int(value) for value in
            producer["branches"][sign]["integer_column_denominators"]]
        assert len(denominators) == 11
        scaled = rational
        for value in denominators:
            scaled *= value
        assert scaled.denominator == 1
        assert scaled.numerator == int(
            producer["branches"][sign]["integer_scaled_eleven_by_eleven_determinant"])
        assert producer["branches"][sign]["joint_literal_rows_rank"] == 11
        assert producer["branches"][sign]["joint_raw_kernel_dimension"] == 0
        branches[sign] = {
            "h12_input0_all_charge_rank": 9,
            "h14_global_all_charge_rank": 2,
            "joint_literal_rank": 11,
            "joint_raw_kernel_dimension": 0,
            "exact_rational_11x11_determinant": str(rational),
            "producer_integer_scaled_determinant_replayed": True,
        }
    report = {
        "schema": "p06-grade10-h12-h14-selected11-joint-raw-independent-v1",
        "passed": True,
        "branches": branches,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in (H12, H14, PRODUCER)},
        "scope": "The nine independently direct-Chevalley-replayed all-charge h12 input0 rows and two h14 full-PBW literal rows have nonzero 11x11 determinant in both sign branches. This proves raw target injectivity on selected11 only. Ambient h11/h13 correction quotient, null selector, other source grades and mixed grades remain open."
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
