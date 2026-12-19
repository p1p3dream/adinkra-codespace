#!/usr/bin/env python3
"""Arithmetic source-block inventory at grade-ten selector height ten."""

import hashlib
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
MANIFEST = BASE / "actual-image-curvature-fourform-grade10-full38-source-manifest.json"
HEIGHT = BASE / "actual-image-curvature-fourform-grade10-height-formula-v3.json"
OUT = BASE / "actual-image-curvature-fourform-grade10-h10-all-block-inventory-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    manifest, height = [json.loads(path.read_text()) for path in (MANIFEST, HEIGHT)]
    assert manifest["passed"] and height["passed"]
    columns = manifest["ordered_columns"]
    assert len(columns) == 38
    blocks = []
    for index, entry in enumerate(columns):
        q, d, first = entry["q"], entry["formal_degree"], entry["first_height"]
        assert d % 2 == 0
        numerator = 10 - q + 1 + d // 2
        if numerator % 2:
            continue
        n = numerator // 2
        j = (10 - n) // 2
        if 0 <= n <= 16 and n % 2 == 0 and n + 2 * j == 10 and j >= entry["s_power"]:
            assert 10 >= first and (10 - first) % 4 == 0
            blocks.append({
                "source_index": index,
                "name": entry["name"],
                "first_height": first,
                "radical_degree": n,
                "s_order": j,
                "payload_sha256": entry["payload_sha256"],
            })
    indices = [block["source_index"] for block in blocks]
    expected = [0, 4, 5, 6, 7, 8, 9, 19, 20, 21, 22, 23, 24, 31, 32, 33, 36]
    assert indices == expected, (indices, expected)
    by_first = {str(h): [block["source_index"] for block in blocks if block["first_height"] == h]
                for h in (2, 6, 10)}
    assert [len(by_first[str(h)]) for h in (2, 6, 10)] == [4, 7, 6]
    receipt = {
        "schema": "p06-grade10-h10-all-block-inventory-v1",
        "passed": True,
        "scope": "Complete generic arithmetic h10 source-block candidate list from the full38 Hom manifest and corrected boost valuation. Actual filtered N-blocks, source normalization, full target and selector remain open. Earlier first-height 0,4,8 channels cannot contribute at h10 because blocks differ by multiples of four.",
        "candidate_count": 17,
        "source_blocks": blocks,
        "indices_by_first_height": by_first,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in (MANIFEST, HEIGHT)},
    }
    OUT.write_text(json.dumps(receipt, sort_keys=True, separators=(",", ":")) + "\n")
    print(OUT, sha(OUT))


if __name__ == "__main__":
    main()
