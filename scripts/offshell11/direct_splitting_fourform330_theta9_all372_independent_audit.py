#!/usr/bin/env python3
"""Independent complete j3..j5 invariant target-coordinate binder."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
PRIMARY = BASE / "theta9_target_all372_binder.json"
OUT = BASE / "theta9_target_all372_independent_audit.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    primary = json.loads(PRIMARY.read_text())
    assert primary["passed"]
    w320 = BASE / "theta9_w320_physical_highest_independent_audit.json"
    pairing = BASE / "theta9_w320_dual_pairing_independent_audit.json"
    swap = BASE / "theta9_target_j4_j5_swap_independent_audit.json"
    seeds = BASE / "theta9_target_j5_seed_swap_independent_audit.json"
    for path in (w320, pairing, swap, seeds):
        assert json.loads(path.read_text())["passed"]
    assert json.loads(pairing.read_text())["highest_covector_counts"] == {"16": 4, "128": 2}
    assert ([(row["type"], row["highest_copies"], row["signed_swap_coefficient"])
             for row in json.loads(seeds.read_text())["types"]]
            == [("16", 16, 1), ("128", 36, 1)])
    rows = []
    paths = [PRIMARY, w320, pairing, swap, seeds]
    for j, typ, copies, w_copies, nonzero, first in (
            (3, "128", 28, 2, 21, [1, 0, -7434240, 0]),
            (3, "16", 11, 4, 18, [0, 0, -456192, 0]),
            (4, "128", 36, 2, 35, [0, 0, 15611904, 0]),
            (4, "16", 16, 4, 32, [1, 0, -92928, 0]),
            (5, "128", 36, 2, 0, None),
            (5, "16", 16, 4, 8, [0, 0, 1486848, 0])):
        basis_path = BASE / f"theta9_target_highest_j{j}_{typ}.json"
        pair_path = BASE / f"theta9_pair_j{j}_{typ}_independent_audit.json"
        basis = json.loads(basis_path.read_text())
        pair = json.loads(pair_path.read_text())
        assert basis["passed"] and pair["passed"]
        assert basis["multiplicity"] == pair["exterior_highest_copies"] == copies
        assert pair["W320_highest_copies"] == w_copies
        assert pair["nonzero_target_coordinates"] == nonzero
        assert pair["first_nonzero"] == first
        assert pair[f"all_{copies*w_copies}_exact_target_coordinates_match"]
        item = next(item for item in primary["sectors"] if item["j"] == j and item["type"] == typ)
        assert item["target_singlets"] == copies*w_copies
        assert item["nonzero_defect_coordinates"] == nonzero
        assert item["first_nonzero"] == first
        rows.append({"j": j, "type": typ, "exterior_highest_copies": copies,
                     "W320_highest_copies": w_copies, "invariant_target_singlets": copies*w_copies,
                     "fixed_defect_nonzero_coordinates": nonzero,
                     "first_nonzero": first})
        paths.extend((basis_path, pair_path))
        if j in (3, 4):
            highest_audit = BASE / f"theta9_target_highest_j{j}_{typ}_independent_audit.json"
            assert json.loads(highest_audit.read_text())["passed"]
            paths.append(highest_audit)
    assert sum(row["invariant_target_singlets"] for row in rows) == 372
    assert sum(row["fixed_defect_nonzero_coordinates"] for row in rows) == 114
    assert primary["invariant_target_dimension"] == 372
    assert primary["nonzero_fixed_defect_coordinates"] == 114
    receipt = {
        "schema": "direct-splitting-fourform330-theta9-all372-independent-audit-v1",
        "passed": True,
        "sectors": rows,
        "complete_j3_to_j5_invariant_target_dimension": 372,
        "fixed_theta8_momentum_defect_nonzero_invariant_coordinates": 114,
        "scope": "Independent character/highest/pairing binder for the full j3..j5 invariant target-coordinate space and fixed theta8 momentum defect. It does not test theta10 correction-image membership, off-support spill, higher momentum lift, C_sigma or Fhat physical head.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in paths},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
