#!/usr/bin/env python3
"""Build a complete physical coordinate frame for invariant theta-nine W320 targets."""

import hashlib
import json
from collections import defaultdict
from pathlib import Path

import direct_splitting_fourform330_d1_320_theta9_pair_sector as pair
import direct_splitting_fourform330_d1_320_theta4_image as image
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as charge

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
PRE = BASE / "theta10_full_character_independent_audit.json"
W = BASE / "theta9_w320_dual_pairing.json"
PHASE = ROOT / "docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json"
OUT = BASE / "coupled_vector_320_theta9_full_invariant_frame_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    pre, w = json.loads(PRE.read_text()), json.loads(W.read_text())
    assert pre["passed"] and w["passed"]
    phase = json.loads(PHASE.read_text())["abstract_spinor_phase_from_physical"]
    g, c, _ = scalar.frame()
    spinor = image.spinor_maps(g, c, phase, charge.charge_dual())
    sectors = []
    bindings = {str(path.relative_to(ROOT)): sha(path) for path in (PRE, W, PHASE)}
    total = 0
    for j in range(10):
        for label in ("16", "128"):
            path = BASE / f"theta9_target_highest_j{j}_{label}.json"
            data = json.loads(path.read_text())
            expected = pre["theta9_target_by_radical_degree"][str(j)][label]
            assert data["passed"] and data["multiplicity"] == expected
            assert data["radical_degree"] == j
            assert data.get("target_type", data.get("external_type")) == label
            owner = defaultdict(list)
            for copy, seed in enumerate(data["basis"]):
                for radical, active, coefficient in seed:
                    owner[tuple(radical), tuple(active)].append((copy, coefficient))
            pivots = []
            product = 1
            for copy in range(expected):
                candidates = [(abs(items[0][1]), key, items[0][1])
                              for key, items in owner.items()
                              if len(items) == 1 and items[0][0] == copy]
                assert candidates, (j, label, copy)
                _, (radical, active), coefficient = min(candidates)
                mask, phase_pair = pair.mapped_mask(radical, active, spinor)
                assert mask.bit_count() == 9 and (mask & 65535).bit_count() == j
                product *= coefficient
                pivots.append({"copy": copy, "physical_mask": mask,
                               "physical_phase": list(phase_pair),
                               "abstract_coefficient": coefficient})
            assert len({row["physical_mask"] for row in pivots}) == expected
            assert product
            if j in (3, 4, 5):
                old_path = (BASE / "theta9_pair_j3_128.json" if (j, label) == (3, "128")
                            else BASE / f"theta9_pair_j{j}_{label}_sector_v2.json")
                old = json.loads(old_path.read_text())
                assert old["passed"] and old["exterior_pivot_minor_diagonal_product"] == product
                assert [(x["physical_mask"], x["physical_phase"], x["abstract_coefficient"])
                        for x in old["exterior_pivot_rows"]] == [
                            (x["physical_mask"], x["physical_phase"], x["abstract_coefficient"])
                            for x in pivots]
                bindings[str(old_path.relative_to(ROOT))] = sha(old_path)
            covectors = w["highest_covectors"][label]["covector_rows"]
            copies = 4 if label == "16" else 2
            assert len(covectors) == copies
            sectors.append({"radical_degree": j, "target_type": label,
                            "exterior_copies": expected, "W320_copies": copies,
                            "coordinate_rows": expected * copies,
                            "exterior_pivot_product": product,
                            "exterior_pivot_rows": pivots})
            total += expected * copies
            bindings[str(path.relative_to(ROOT))] = sha(path)
    assert total == pre["physical_target_total"] == 660
    result = {
        "schema": "coupled-vector-320-theta9-full-invariant-frame-v1",
        "passed": True,
        "invariant_target_dimension": total,
        "sector_count": len(sectors),
        "sectors": sectors,
        "W320_pairing_sha256": sha(W),
        "input_sha256": bindings,
        "proof_scope": "Each abstract exterior highest-copy basis has a unique singleton pivot with nonzero coefficient. The physical spinor permutation maps these to distinct theta-nine masks. The saved W320 charge pairing supplies independent highest covectors, four for type16 and two for type128. The exact character count is 660, so the sectorwise coordinate map is injective on the full Spin9-invariant theta-nine target.",
        "boundary": "Complete invariant target coordinate frame only. No fourth-order defect or correction image is evaluated here. It applies only to Spin9-invariant sources and momenta fixed by the same transverse Spin9.",
    }
    OUT.write_text(json.dumps(result, sort_keys=True, indent=2) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT), total)


if __name__ == "__main__":
    main()
