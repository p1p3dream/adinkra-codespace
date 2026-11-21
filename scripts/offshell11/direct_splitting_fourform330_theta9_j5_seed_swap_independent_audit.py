#!/usr/bin/env python3
"""Exact all-seed j4 to j5 factor-swap audit for both target types."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
SWAP = BASE / "theta9_target_j4_j5_swap_independent_audit.json"
OUT = BASE / "theta9_target_j5_seed_swap_independent_audit.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    swap = json.loads(SWAP.read_text())
    assert swap["passed"] and swap["exterior_block_swap_sign"] == 1
    rows = []
    paths = [SWAP]
    for typ, copies in (("16", 16), ("128", 36)):
        left_path = BASE / f"theta9_target_highest_j4_{typ}.json"
        right_path = BASE / f"theta9_target_highest_j5_{typ}.json"
        left = json.loads(left_path.read_text())
        right = json.loads(right_path.read_text())
        assert left["passed"] and right["passed"]
        assert left["multiplicity"] == right["multiplicity"] == copies
        assert left["weight_columns"] == right["weight_columns"]
        assert left["raising_rows"] == right["raising_rows"]
        assert right["factor_swap_sha256"] == sha(left_path)
        assert len(left["basis"]) == len(right["basis"]) == copies
        terms = 0
        for left_seed, right_seed in zip(left["basis"], right["basis"]):
            assert [[active, radical, coefficient]
                    for radical, active, coefficient in left_seed] == right_seed
            terms += len(left_seed)
        rows.append({"type": typ, "highest_copies": copies,
                     "seed_terms_exactly_swapped": terms,
                     "signed_swap_coefficient": 1})
        paths.extend((left_path, right_path))
        del left, right
    receipt = {
        "schema": "direct-splitting-fourform330-theta9-j5-seed-swap-independent-audit-v1",
        "passed": True,
        "types": rows,
        "scope": "All j5 highest seed coefficients exactly equal signed +1 factor swaps of independently audited j4 seeds; the complete raising-operator permutation is separately audited. Physical W320 pairing and theta10 lift remain separate.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in paths},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
