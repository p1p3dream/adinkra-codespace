#!/usr/bin/env python3
"""Typed candidate inventory for the next grade-ten source heights."""

import hashlib
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
FILES = [
    BASE / "actual-image-curvature-fourform-grade10-full38-source-manifest.json",
    BASE / "actual-image-curvature-fourform-grade10-height-formula-v3.json",
]
OUT = BASE / "actual-image-curvature-fourform-grade10-h8-h10-candidate-inventory-v1.json"


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    manifest, heights = [json.loads(p.read_text()) for p in FILES]
    assert manifest["passed"] and heights["passed"]
    columns = manifest["ordered_columns"]
    out = {}
    for h, expected in ((8,9),(10,6)):
        entries = [dict(source_index=i, **e) for i,e in enumerate(columns) if e["first_height"] == h]
        assert len(entries) == expected
        for e in entries:
            d = e["formal_degree"]
            # Use h=N+2j and j=(q-1+N-d/2)/2.
            n = (h - e["q"] + 1 + d//2)//2
            assert 0 <= n <= 16 and (h-n)%2 == 0
            e["first_radical_degree"] = n
        out[str(h)] = entries
    receipt = {
        "schema": "p06-grade10-h8-h10-candidate-inventory-v1",
        "passed": True,
        "scope": "Complete generic-height source candidate inventory. Actual filtered first jets, target rank, ambient corrections and selector remain open.",
        "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in FILES},
        "h8": out["8"],
        "h10": out["10"],
        "ambient_preimage_h7": "N7+sN5+s^2N3+s^3N1",
        "ambient_preimage_h9": "N9+sN7+s^2N5+s^3N3+s^4N1",
    }
    OUT.write_text(json.dumps(receipt, sort_keys=True, separators=(",", ":")) + "\n")
    print(OUT, sha(OUT))


if __name__ == "__main__":
    main()
