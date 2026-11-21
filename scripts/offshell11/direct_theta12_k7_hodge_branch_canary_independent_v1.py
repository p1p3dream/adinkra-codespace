#!/usr/bin/env python3
"""Check external Hodge pairing and 84 branch sign under k5→k7 swap."""

import hashlib
import json
from pathlib import Path

import direct_splitting_fourform330_d1_320_theta4_image as image


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
OUT = BASE / "theta12_k7_hodge_branch_canary_independent_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    ext = (0, 1, 2)
    paired, metric = image.inverse_form_metric(ext)
    assert paired == (6, 7, 8) and metric == -4
    branch = {label: image.vector_transport(ext, label) for label in ("84p", "84n")}
    assert len(branch["84p"]) == len(branch["84n"]) == 16
    form0, form1 = (0, 2, 4, 6), (1, 2, 4, 6)
    assert branch["84p"][form0] == branch["84n"][form0] == -1
    assert branch["84p"][form1] == -1 and branch["84n"][form1] == 1
    # The source factor swap changes only exterior spinor order, not the
    # external form coevaluation or its 84± relative sign.
    assert metric * branch["84p"][form1] == 4
    assert metric * branch["84n"][form1] == -4
    report = {
        "schema": "direct-theta12-k7-hodge-branch-canary-independent-v1",
        "passed": True,
        "external_form": list(ext),
        "paired_form": list(paired),
        "hodge_metric": metric,
        "physical_form0": list(form0),
        "physical_form1": list(form1),
        "84p_form1_coevaluated_coefficient": 4,
        "84n_form1_coevaluated_coefficient": -4,
        "input_sha256": {"scripts/offshell11/direct_splitting_fourform330_d1_320_theta4_image.py":
                          sha(ROOT / "scripts/offshell11/direct_splitting_fourform330_d1_320_theta4_image.py")},
        "scope": "One exact external Hodge/R-J transport control for the two physical 84 branches. Exterior k5→k7 factor swap does not alter external coevaluation. This is not a full physical k7 correction-column replay.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
