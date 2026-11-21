#!/usr/bin/env python3
"""Bound the missing intrinsic Fhat transfer for the strict four-form probes."""

from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCALAR = ROOT / "results/constrained_construction_scalar14_image_generator_v1/normal.json"
NEW_SCALAR = ROOT / "results/direct_splitting_fourform330_scalar_20261031/receipt.json"
NEW_HIGH = ROOT / "results/direct_splitting_fourform330_high_20261031/receipt.json"
OLD_HIGH = ROOT / "results/direct_splitting_grade14_strict_source_high_row_20261031/receipt.json"
OUT = ROOT / "results/direct_splitting_fourform330_fhat_transfer_20261031/contract.json"


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    x = json.loads(SCALAR.read_text())
    scalar = json.loads(NEW_SCALAR.read_text())
    high = json.loads(NEW_HIGH.read_text())
    old_high = json.loads(OLD_HIGH.read_text())
    assert x["passed"] and x["valuation"] == 3
    assert scalar["passed"] and high["passed"] and old_high["passed"]
    projections = {z["degree"]: z for z in x["degree_projections"]}
    u, v = projections[13], projections[3]
    preimage = [Fraction(a, x["preimage_den"]) for a in x["preimage_num"]]
    row = [Fraction(a, u["u_den"]) for a in u["u_num"]]
    covector = [Fraction(a, v["v_den"]) for a in v["v_num"]]
    pairing = sum(a * b for a, b in zip(covector, preimage))
    assert pairing == 16
    assert [i for i, a in enumerate(row) if a] == [6, 7, 10, 11, 12, 13]
    # The unique scalar image has no coefficient in O/(s^2): its first
    # nonzero matrix block is s^3 u_13 v_3^T / 16.
    first = next((i, a) for i, a in enumerate(row) if a)
    assert first == (6, Fraction(-27, 16))
    assert scalar["normalized_scalar_units"] == {"44x36": "-9/8", "84x84": "9/8"}
    assert high["rank_two"] and high["projected_support"] == [64, 64]
    assert "high-envelope" in high["boundary"]
    assert "high-envelope" in old_high["boundary"]
    report = {
        "schema": "strict-fourform330-fhat-transfer-contract-v1",
        "passed": True,
        "bindings": {str(p.relative_to(ROOT)): digest(p) for p in
                     (SCALAR, NEW_SCALAR, NEW_HIGH, OLD_HIGH)},
        "old_scalar14_primitive_first_coefficient": {
            "valuation": 3,
            "image_component": 13,
            "first_nonzero_basis_coordinate": first[0],
            "coefficient": str(first[1]),
            "v3_pairing_with_b": str(pairing),
            "fhat_scalar14_mod_s_squared": "zero on the entire scalar14 source lattice",
        },
        "new_scalar_four_coordinate_ratios": scalar["normalized_scalar_units"],
        "new_high_probe": {
            "projected_support": high["projected_support"],
            "rank_two_minor": high["exact_rank2_minor"],
            "operator_actually_computed": "q6 projector applied to L0 source symbol, not Fhat",
        },
        "acceptance_criteria": {
            "scalar": "Compute the complete Spin9-singlet source in the archived 14-mode basis through s^4, then verify v3(source)/16 is an O-unit multiple of v3(b)/16. Equivalently compute Fhat(source) in the intrinsic scalar image basis and compare its s^3 coefficient; four selected Morita coordinates do not suffice without a certified full-basis adapter.",
            "odd16": "A direct Fhat Smith computation would compare two image columns after established common powers. It is not necessary when the saved universal type16 transfer lemma applies: Fhat factors through P6, N2 overlaps are units, N0 type16 is absent, and higher even N images are s-multiples. The exact new P6 rank-two minor then gives intrinsic lattice equality by Nakayama, provided source typing/integrality/parity hold.",
            "fiber": "Use I=Fhat(U_O) and the intrinsic quotient I/sI, not im(Fhat mod s) or a unit-p2 Fock specialization. Transport source and Fhat by the same split-null Clifford/Morita bridge and retain all right-spectator columns.",
        },
        "squared_jet_attempt": "Direct Fhat comparison modulo s^2 is identically zero on the old scalar14 source, since its first Smith valuation is 3. A meaningful scalar comparison must first divide in the intrinsic image lattice, or retain coefficients through at least s^3 (preferably s^4 for a unit test). A direct high16 Fhat jet adapter is absent, but the saved universal transfer lemma can replace it.",
        "scope": "Exact scalar transfer gap and direct-jet limitation. The high16 intrinsic transfer follows separately from the saved universal lemma plus the new P6 rank-two source witness; this contract alone does not prove failure of transfer, physical head, or off-shell closure.",
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": digest(OUT),
                      "old_scalar_leading": str(first[1]), "status": "scalar adapter missing"}))


if __name__ == "__main__":
    main()
