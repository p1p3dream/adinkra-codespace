#!/usr/bin/env python3
"""Independently derive all 17 guided j5 physical masks from exterior pivots."""

import hashlib
import json
from pathlib import Path

import direct_splitting_fourform330_d1_320_theta10_k3_126_batch as batch

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
OUT = BASE / "theta12_j5_masks_independent_audit_v1.json"


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    phase = json.loads(batch.PHASE.read_text())["abstract_spinor_phase_from_physical"]
    g, c, _ = batch.scalar.frame()
    spinor = batch.image.spinor_maps(g, c, phase, batch.cd.charge_dual())
    target_path = BASE / "theta11_pair_j4_16.json"
    target = json.loads(target_path.read_text())
    guided_path = BASE / "theta12_j5_guided_p3_v1.json"
    guided = json.loads(guided_path.read_text())
    seen = set()
    masks = []
    for pivot in target["exterior_pivot_rows"][:3]:
        radial, active = set(pivot["radical"]), set(pivot["active"])
        for moved in sorted(active - radial):
            newrad = tuple(sorted(radial | {moved}))
            newact = tuple(sorted(active - {moved}))
            physical, _ = batch.pair.mapped_mask(newrad, newact, spinor)
            if physical in seen:
                continue
            seen.add(physical)
            masks.append({"moved_abstract_spinor": moved, "physical_mask": physical,
                          "radical": list(newrad), "active": list(newact)})
    assert masks == guided["target_masks"] and len(masks) == 17
    assert all(x["physical_mask"].bit_count() == 11 and
               (x["physical_mask"] & 65535).bit_count() == 5 for x in masks)
    report = {"schema": "theta12-j5-masks-independent-audit-v1", "passed": True,
              "physical_mask_count": 17, "exterior_pivots_used": 3,
              "all_masks_match_source_morita_mapping": True,
              "bindings": {str(p.relative_to(ROOT)): sha(p) for p in
                           (batch.PHASE, target_path, guided_path)},
              "scope": "Independent exact derivation of all 17 guided physical j5 masks from the first three j4/type16 exterior pivots via the spinor R·J/Morita mapping, including occupancy and duplicate checks. This validates selected-row ABI, not completeness of j5 invariant target."}
    assert not OUT.exists()
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))


if __name__ == "__main__":
    main()
