#!/usr/bin/env python3
"""Injective physical pivots for the complete j5 theta-eleven invariant target."""

import argparse
from collections import defaultdict
from hashlib import sha256
import json
from pathlib import Path

import direct_splitting_fourform330_d1_320_theta11_pair_sector as pair_sector
import direct_splitting_fourform330_d1_320_theta4_image as image
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
PHASE = ROOT / "docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("label", choices=("16", "128"))
    args = parser.parse_args()
    label = args.label
    highest_path = BASE / f"theta11_target_highest_fast_j5_{label}.json"
    highest = json.loads(highest_path.read_text())
    prepath = BASE / "theta12_lift_preflight.json"
    pre = json.loads(prepath.read_text())
    expected = pre["theta11_target_by_radical_degree"][5][label]
    assert highest["passed"] and highest["radical_degree"] == 5
    assert highest["target_type"] == label and highest["multiplicity"] == expected
    phase = json.loads(PHASE.read_text())["abstract_spinor_phase_from_physical"]
    g, c, _ = scalar.frame()
    spinor = image.spinor_maps(g, c, phase, cd.charge_dual())
    owners = defaultdict(list)
    for copy, seed in enumerate(highest["basis"]):
        for radical, active, coefficient in seed:
            owners[tuple(radical), tuple(active)].append((copy, coefficient))
    pivots = []
    product = 1
    for copy in range(expected):
        candidates = [(abs(items[0][1]), key, items[0][1])
                      for key, items in owners.items()
                      if len(items) == 1 and items[0][0] == copy]
        assert candidates, copy
        _, (radical, active), coefficient = min(candidates)
        mask, physical_phase = pair_sector.mapped_mask(radical, active, spinor)
        assert mask.bit_count() == 11 and (mask & 65535).bit_count() == 5
        product *= coefficient
        pivots.append({"copy": copy, "radical": list(radical), "active": list(active),
                       "abstract_coefficient": coefficient, "physical_mask": mask,
                       "physical_phase": list(physical_phase)})
    assert len({item["physical_mask"] for item in pivots}) == expected
    wpath = BASE / "theta9_w320_dual_pairing.json"
    w = json.loads(wpath.read_text())
    highest_covectors = w["highest_covectors"][label]["covector_rows"]
    spin_copies = 4 if label == "16" else 2
    assert len(highest_covectors) == spin_copies
    report = {
        "schema": "direct-splitting-fourform330-theta11-j5-target-pivots-v1",
        "passed": True,
        "radical_degree": 5,
        "target_type": label,
        "W320_highest_copies": spin_copies,
        "exterior_highest_copies": expected,
        "paired_invariant_target_dimension": spin_copies * expected,
        "exterior_pivot_rows": pivots,
        "exterior_pivot_minor_diagonal_product": product,
        "bindings": {str(path.relative_to(ROOT)): digest(path)
                     for path in (highest_path, prepath, PHASE, wpath)},
        "proof": "Each exterior highest copy has a unique nonzero abstract coordinate, giving an injective physical pivot matrix after the corrected R·J transport. The nondegenerate W320 highest covectors complete the invariant target pairing.",
        "boundary": "Target Clebsch and physical coordinate injection only. No momentum residual, correction image, first-lift membership, C_sigma or Fhat claim.",
    }
    out = BASE / f"theta11_pair_j5_{label}.json"
    out.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(out.relative_to(ROOT)),
                      "sha256": digest(out), "target_complex": spin_copies * expected,
                      "unique_pivots": expected}))


if __name__ == "__main__":
    main()
