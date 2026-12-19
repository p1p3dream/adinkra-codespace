#!/usr/bin/env python3
"""Bind the universal intrinsic odd-16 transfer lemma to the strict 330 maps."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OLD = ROOT / "docs/direct-splitting-grade14-vector-odd16-head-obstruction-20261031.md"
OVERLAP = ROOT / "docs/constrained-construction-scalar-image-outgoing-weight-audit-20260913.md"
SOURCE = ROOT / "docs/constrained-construction-physical-socle-actual-two-constraint-bridge-20260913.md"
HIGH = ROOT / "results/direct_splitting_fourform330_high_20261031/receipt.json"
INDEPENDENT = ROOT / "results/direct_splitting_fourform330_high_20261031/independent_audit.json"
VECTOR_PARITY = ROOT / "results/direct_splitting_grade14_odd16_high_projection_20261031/receipt.json"
NOTE = ROOT / "docs/direct-splitting-fourform330-high16-integral-transfer-independent-audit-20261031.md"
CONTRACT = ROOT / "results/direct_splitting_fourform330_fhat_transfer_20261031/contract.json"
OUT = ROOT / "results/direct_splitting_fourform330_high_20261031/integral_transfer_audit.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    old, overlap, source = OLD.read_text(), OVERLAP.read_text(), SOURCE.read_text()
    h, ind = json.loads(HIGH.read_text()), json.loads(INDEPENDENT.read_text())
    parity = json.loads(VECTOR_PARITY.read_text())
    contract = json.loads(CONTRACT.read_text())
    assert "K_{16,N0}=0" in old and "9/512" in old and "1/2048" in old
    assert "F(1)=F(1)P" in old and "Nakayama" in old
    assert "alpha6=2(1/64)^2=1/2048" in overlap
    assert "identically over O" in source and "1,16" in source
    assert h["passed"] and h["rank_two"] and h["projected_support"] == [64, 64]
    assert h["source_lie_coordinate_checks"] == 774144
    assert h["operator_lie_entry_checks"] == 3096576
    assert h["opposite_null_block_checks"] == 86016
    assert parity["passed"] and parity["all_s_transverse_odd_radical_parity_records"] == 366112
    minor = h["exact_rank2_minor"]
    assert minor[:4] == [1, 110, 1, 158] and minor[4] != 0 and minor[5] == 0
    assert ind["passed"] and ind["rank_two_replay"]
    assert contract["passed"] and contract["old_scalar14_primitive_first_coefficient"]["valuation"] == 3
    assert "Gamma4D" in NOTE.read_text()
    report = {
        "schema": "strict-fourform330-high16-integral-transfer-audit-v1",
        "passed": True,
        "bindings": {str(p.relative_to(ROOT)): sha(p) for p in
                     (OLD, OVERLAP, SOURCE, HIGH, INDEPENDENT, VECTOR_PARITY, NOTE, CONTRACT)},
        "exact_new_projected_minor": minor,
        "old_N2_high_overlaps": ["9/512", "1/2048"],
        "old_even_N_image_generation": "F(s) of N2 high lines generates complete old type16 even-N image over O; N0 type16 absent, higher even degrees are s-multiples",
        "new_source_hypotheses": ["O-integral p(s) polynomial lift", "Spin9 type16 covariance", "pure N2 leading source", "even radical parity: 366112 old Weyl terms odd before N1 source and fourform Clifford operator has even radical parity", "both C_sigma branches by complete type16 source theorem", "rank2 P6 leading minor"],
        "conclusion": "Strict unrestricted fourform330 high16 Fhat image sublattice equals old complete incoming even-N type16 image lattice over O, by the saved universal transfer lemma and Nakayama.",
        "unproved": ["scalar image-lattice equality", "retention of both lines in ker Gamma4D", "full 330 image head", "physical quotient or off-shell closure"],
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT), "minor": minor}))


if __name__ == "__main__":
    main()
