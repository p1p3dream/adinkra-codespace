#!/usr/bin/env python3
"""Bind PBW atomic, image, and membership signed-64-bit prelaunch bounds."""
from __future__ import annotations

from hashlib import sha256
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
PRIOR = P06 / "actual-image-curvature-fourform-grade8-full47-assembly-i64-preflight-v1.json"
OUT = P06 / "actual-image-curvature-fourform-grade8-full47-i64-preflight-v2.json"
MAX_BLOCK = 222
IMAGE_FACTOR = 4620
MEMBERSHIP_FACTOR = 14400
LIMIT = (1 << 63) - 1


def sha(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def main() -> None:
    assert not OUT.exists()
    previous = json.loads(PRIOR.read_text())
    assert previous["passed"] and len(previous["entries"]) == 47
    rows = []
    for row in previous["entries"]:
        path = ROOT / row["source"]
        assert sha(path) == row["payload_sha256"]
        bound = row["per_cell_order_independent_abs_bound"]
        image = bound * IMAGE_FACTOR * MAX_BLOCK
        membership = bound * MEMBERSHIP_FACTOR * MAX_BLOCK
        assert bound < LIMIT and image < LIMIT and membership < LIMIT
        rows.append({**row, "image_i64_prelaunch_bound": image,
                     "membership_i64_prelaunch_bound": membership})
    result = {
        "schema": "p06-grade8-full47-i64-preflight-v2",
        "passed": True,
        "source_count": 47,
        "max_block": MAX_BLOCK,
        "i64_limit": LIMIT,
        "max_atomic_partial_sum_bound": max(r["per_cell_order_independent_abs_bound"] for r in rows),
        "max_image_bound": max(r["image_i64_prelaunch_bound"] for r in rows),
        "max_membership_bound": max(r["membership_i64_prelaunch_bound"] for r in rows),
        "max_mapped_atomic_contributions": max(r["mapped_atomic_contributions"] for r in rows),
        "entries": rows,
        "input_sha256": {str(PRIOR.relative_to(ROOT)): sha(PRIOR)},
        "supersedes_v1_scope_sentence": "The earlier 23e12 figure summed magnitudes over all mapped outputs, not the sharp per-cell PBW bound. The exact per-cell bound is 139541327328; both image and membership products fit signed 64-bit before launch.",
        "scope": "Prelaunch arithmetic only for all47 grade-eight cyclic source payloads, with source grade determined by each payload header. Every PBW atomic partial sum is bounded in absolute value independently of scheduling. The product bounds also cover image and membership kernels for maximum target block222. GPU source/C_sigma/Fhat rank and selector are not computed by this receipt.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT), result["max_membership_bound"])


if __name__ == "__main__":
    main()
