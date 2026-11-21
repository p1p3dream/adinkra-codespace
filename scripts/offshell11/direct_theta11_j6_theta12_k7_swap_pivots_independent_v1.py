#!/usr/bin/env python3
"""Map one existing free coordinate per exterior family under factor swap."""

import hashlib
import json
from pathlib import Path

import direct_theta11_j6_theta12_k7_swap_canary_independent_v1 as canary
import direct_splitting_fourform330_d1_320_theta11_target_highest as target
import direct_splitting_fourform330_d1_320_theta12_source_highest as source


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
OUT = BASE / "theta11_j6_theta12_k7_swap_pivots_independent_v1.json"


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def run(path, old_degree, new_degree, label, module, old_index, parity):
    old_columns = module.columns_at_weight(old_degree, module.TARGETS[label])
    new_columns = module.columns_at_weight(new_degree, module.TARGETS[label])
    assert len(old_columns) == len(new_columns)
    old = old_columns[old_index]
    new = (old[1], old[0])
    new_index = new_columns.index(new)
    seed = canary.first_vector(path)
    value = next(coefficient for radical, active, coefficient in seed
                 if (tuple(radical), tuple(active)) == old)
    assert isinstance(value, int)
    return {"old_index": old_index, "old_exterior_key": [list(x) for x in old],
            "old_coefficient": value, "new_index": new_index,
            "new_exterior_key": [list(x) for x in new],
            "signed_new_coefficient": parity * value,
            "weight_columns": len(old_columns)}


def main():
    assert not OUT.exists()
    t = run(canary.TARGET, 5, 6, "16", target, 73212, 1)
    s = run(canary.SOURCE, 5, 7, "84", source, 30459, -1)
    assert t["new_index"] == 86566 and t["signed_new_coefficient"] == 6
    assert s["new_index"] == 131383 and s["signed_new_coefficient"] == -8
    report = {
        "schema": "direct-theta11-j6-theta12-k7-swap-pivots-independent-v1",
        "passed": True,
        "target_type16": t,
        "correction_type84": s,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                          (canary.TARGET, canary.SOURCE, BASE / "theta11_j6_theta12_k7_swap_canary_independent_v1.json")},
        "scope": "One original free coordinate per family mapped to the swapped weight-column ordering with exterior parity. The mapped index need not be a free column of a newly row-reduced raising matrix. No full basis or physical image claim.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
