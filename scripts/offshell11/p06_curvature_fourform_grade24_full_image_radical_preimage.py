#!/usr/bin/env python3
"""Exact auxiliary-sl2 N2 preimage constants for the grade-24 radical gate."""

from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from math import comb
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
WEIGHT = BASE / "actual-image-curvature-fourform-grade24-selector-weight-preflight.json"
PROOF = ROOT / "docs/constrained-construction-outgoing-socle-projector-proof-20260913.md"
OUT = BASE / "actual-image-curvature-fourform-grade24-full-image-radical-preimage.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def amplitude(j: int) -> Fraction:
    k = j - 6
    coefficient = sum(comb(k, r) * (-1) ** (k - r) * comb(j + 6, k - r)
                      for r in range(k + 1))
    return Fraction(coefficient, 2 ** j)


def main() -> None:
    weight = json.loads(WEIGHT.read_text())
    proof = PROOF.read_text()
    assert weight["passed"] and [x["h"] for x in weight["source_weight_blocks"]] == [3, 5, 7]
    assert "F²=s^8 F" in proof and "alpha_7=9/512" in proof and "alpha_6=1/2048" in proof
    amplitudes = {j: amplitude(j) for j in (6, 7, 8)}
    alphas = {j: 2 * amplitudes[j] ** 2 for j in amplitudes}
    assert alphas == {6: Fraction(1, 2048), 7: Fraction(9, 512), 8: Fraction(1, 8)}
    assert {j: 1 / alphas[j] for j in alphas} == {
        6: 2048, 7: Fraction(512, 9), 8: 8}
    receipt = {
        "schema": "p06-grade24-full-image-radical-preimage-v1",
        "passed": True,
        "auxiliary_spin_range": [6, 7, 8],
        "reason": "The full auxiliary sl2 has |q|<=8, while F(1) has both left and right support on q²=36. Hence only spins j=6,7,8 can occur in any F(1) image, independent of Spin9 multiplicity.",
        "n2_to_q6_amplitudes": {str(j): str(amplitudes[j]) for j in amplitudes},
        "double_projection_alpha": {str(j): str(alphas[j]) for j in alphas},
        "formula": "For z in im F(1) with even radical parity, b2=D2[2048 Pi6+(512/9) Pi7+8 Pi8]z satisfies F(1)b2=z. Pi_j is the K=j(j+1) spectral projector within the q²=36 envelope.",
        "grade24_application": "Let B_h be the exact h=3,5,7 source blocks. For a radical charge R(s)=t T^-1 R(1)T, set z_h=R(1)F(1)B_h and b2_h=D2[2048 Pi6+(512/9)Pi7+8Pi8]z_h. Then R(s)F(s)b(s)=s F(s)(b2_3+s b2_5+s² b2_7). This proves radical annihilation of the grade24 image class in the FULL image fiber I/sI.",
        "constrained_boundary": "The b2_h are exact full-source preimages, but have not been proved to lie in C_sigma. Therefore this does not yet prove radical annihilation in I_Csigma/s I_Csigma. The known C_sigma image-lattice equality covers types1,16,9 only and cannot be silently extended to every odd target type.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in (WEIGHT, PROOF)},
    }
    OUT.write_text(json.dumps(receipt, sort_keys=True, indent=2) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
