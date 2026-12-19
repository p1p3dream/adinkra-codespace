#!/usr/bin/env python3
"""B4 target-character check for total768 N1 constraint channels."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import Counter
from pathlib import Path

from vector_grade14_strict_source_character_bound import (
    multiplicity, symmetric_tracefree, tensor_weights, weights_exterior,
)

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
SOURCE = ROOT / "docs/constrained-construction-physical-socle-actual-two-constraint-bridge-20260913.md"
CHARACTER = BASE / "actual-image-selector-three-factor-morita-character-audit.json"
OUT = BASE / "actual-image-selector-n1-768-constraint-target-character.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert "image is precisely the two672 modules" in SOURCE.read_text()
    assert json.loads(CHARACTER.read_text())["passed"]
    w44 = symmetric_tracefree()
    w84 = weights_exterior(3)
    w16 = Counter({tuple(weight): 1 for weight in itertools.product((1, -1), repeat=4)})
    w128 = tensor_weights(weights_exterior(1), w16) - w16
    assert [sum(w.values()) for w in (w44, w84, w128)] == [44, 84, 128]
    target = (3, 3, 3, 1)
    source672 = (3, 3, 3, 3)
    multiplicities = {name: multiplicity(source672, weight, target)
                      for name, weight in (("44", w44), ("84", w84), ("128", w128))}
    assert multiplicities == {"44": 1, "84": 1, "128": 0}
    receipt = {
        "schema": "p06-selector-n1-768-constraint-target-character-v1",
        "passed": True,
        "total_type768_highest_doubled": list(target),
        "N_old_reduced_target_highest_doubled": list(source672),
        "total768_multiplicity_in_672_tensor_right_spectator": multiplicities,
        "M_sigma_target_768_multiplicity": 0,
        "right128_sector_source_N1_total768_multiplicity": 10,
        "generic_null_character_inference": "Both M_sigma and N_old have no total Spin9 type768 target in the right128 spectator sector, so their restrictions to any total768 source isotypic in that sector vanish by equivariance at the generic null representation level. This does not construct an O-integral source lattice basis or its h1 leading symbols.",
        "nonnull_z_warning": "Pure-left nonnull z-frame M/N witnesses cannot be used to exclude these total768 null channels; tensoring with the transforming right128 spectator changes the total Spin9 character.",
        "scope": "Exact target-character and generic-null representation screen. Integral DVR liftability, U_phys Fhat image and physical selector remain open.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in (SOURCE, CHARACTER)},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), multiplicities)


if __name__ == "__main__":
    main()
