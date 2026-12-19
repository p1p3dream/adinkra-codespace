#!/usr/bin/env python3
"""Non-hook A-A holdout for the frozen ten-copy W320/W1408 hook repair."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p04_w1408_old_affine_form11_aa import aa_entry

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
FROZEN = BASE / "all11_gauge_solution.json"
HOOK = BASE / "new_fermion320_gamma2_hook_repair.json"
OUT = BASE / "new_fermion320_hook_repair_form11_holdout.json"


def main():
    old = json.loads(FROZEN.read_text())
    hook = json.loads(HOOK.read_text())
    assert hook["passed"] and hook["translation_coefficient"] == "1"
    coeff = [Fraction(x) for x in next(item for item in old["per_irrep"]
                                       if item["irrep"] == "form1")["coefficient_matrix"][0]]
    diagonal = [aa_entry(coeff, i, i) for i in range(1, 11)]
    assert diagonal == [Fraction(-27)] * 10
    # K_A form11-X0 gauge rows arise only from the old gravitino vector0,
    # so no spatial target component is gauge-valued.
    result = {
        "passed": True,
        "momentum": "e0", "charge_pair": [0, 0],
        "auxiliary": "original frozen ten-copy A",
        "source_and_target_copy": "form11-X0",
        "spatial_basis_sources_checked": 10,
        "all_spatial_old_AA_diagonal_values": [str(x) for x in diagonal],
        "new_W320_source_on_form11_X0": "0 by chosen source-copy support",
        "new_W1408_source_on_form11_X0": "0 by chosen source-copy support",
        "K_A_projection_to_form11_X0_spatial": "0",
        "translation_coefficient_from_repaired_hook_block": "1",
        "ungauged_spatial_residual": str(diagonal[0] - 1),
        "complete_pair00_AA_closure_for_this_mixed_candidate": False,
        "scope": "Exact ten-spatial-vector non-hook quotient holdout for the specific W320/W1408 pure-hook repair. Additional W source channels, changed old laws, larger gauge image or other representations remain open.",
        "input_sha256": {str(path.relative_to(ROOT)): hashlib.sha256(path.read_bytes()).hexdigest()
                         for path in (FROZEN, HOOK)},
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(diagonal[0], result["ungauged_spatial_residual"])


if __name__ == "__main__":
    main()
