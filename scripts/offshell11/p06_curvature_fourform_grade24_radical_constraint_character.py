#!/usr/bin/env python3
"""Exact B4 character bound for the constrained grade-24 radical gate."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

from vector_grade14_strict_source_character_bound import (
    multiplicity, symmetric_tracefree, weights_exterior,
)

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-radical-constraint-character.json"
SOURCE = ROOT / "docs/constrained-construction-physical-socle-actual-two-constraint-bridge-20260913.md"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def dimension(weight: tuple[int, ...]) -> int:
    from fractions import Fraction
    rho = (7, 5, 3, 1)
    shifted = [weight[i] + rho[i] for i in range(4)]
    result = Fraction(1)
    for i in range(4):
        result *= Fraction(shifted[i], rho[i])
        for j in range(i + 1, 4):
            result *= Fraction((shifted[i] - shifted[j]) * (shifted[i] + shifted[j]),
                               (rho[i] - rho[j]) * (rho[i] + rho[j]))
    assert result.denominator == 1
    return result.numerator


def main() -> None:
    source = SOURCE.read_text()
    assert "image is precisely the two672 modules" in source
    w44, w36, w84 = symmetric_tracefree(), weights_exterior(2), weights_exterior(3)
    assert sum(w44.values()) == 44 and sum(w36.values()) == 36 and sum(w84.values()) == 84
    highest = {"16": (1, 1, 1, 1), "128": (3, 1, 1, 1),
               "432": (3, 3, 1, 1), "768": (3, 3, 3, 1)}
    assert {name: dimension(weight) for name, weight in highest.items()} == {
        "16": 16, "128": 128, "432": 432, "768": 768}
    assert sum(dimension(weight) for weight in highest.values()) == 16 * 84
    target = (3, 3, 3, 3)
    result = {name: {"44": multiplicity(weight, w44, target),
                     "84": multiplicity(weight, w84, target)}
              for name, weight in highest.items()}
    assert result == {"16": {"44": 0, "84": 0},
                      "128": {"44": 0, "84": 1},
                      "432": {"44": 0, "84": 1},
                      "768": {"44": 1, "84": 1}}
    source_n2 = {name: {"36": multiplicity(highest["128"], w36, weight),
                        "84": multiplicity(highest["128"], w84, weight)}
                 for name, weight in highest.items()}
    assert source_n2 == {"16": {"36": 1, "84": 1},
                         "128": {"36": 2, "84": 2},
                         "432": {"36": 1, "84": 2},
                         "768": {"36": 1, "84": 1}}
    receipt = {
        "schema": "p06-grade24-radical-constraint-B4-character-v1",
        "passed": True,
        "radical_target_decomposition": "84 tensor16 =16+128+432+768, each once",
        "doubled_highest_weights": highest,
        "n_old_672_multiplicity_by_spectator": result,
        "n2_source_multiplicity_by_radical_form": source_n2,
        "h3_candidate_dimensions_by_target": {"16": 2, "128": 5, "432": 3, "768": 2},
        "h3_candidate_explanation": "At N2, radical Lambda2(16)=36+84 and the odd active factor is128. N0 adds one odd128 source and nothing to the other targets. These are source multiplicity dimensions before the C_sigma constraints or F map.",
        "m_sigma_possible_target": "Only 128 among these spinorial targets, since the M_sigma Morita image has character 44+84|128.",
        "bounded_residual_channels": "Per branch: at most one M_sigma target128 row, and for each of the two q=+/-3 672 copies, N_old multiplicities 128:1, 432:1, 768:2. These are representation-channel upper bounds, not evaluated residual coefficients.",
        "known_zero_target": "The whole type16 isotypic lies in C_sigma integrally by the pinned source theorem, so no residual solve is needed there.",
        "input_sha256": {str(SOURCE.relative_to(ROOT)): sha(SOURCE)},
        "scope": "Exact B4 Weyl-alternating character bound. It does not evaluate the three h-block N2 preimages or prove constrained radical annihilation.",
    }
    OUT.write_text(json.dumps(receipt, sort_keys=True, indent=2) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
