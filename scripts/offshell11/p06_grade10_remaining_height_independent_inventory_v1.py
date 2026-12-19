#!/usr/bin/env python3
"""Independent finite fixed-N boost inventory of the full grade10 source family."""

import hashlib
import json
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
MANIFEST = BASE / "actual-image-curvature-fourform-grade10-full38-source-manifest.json"
FORMULA = BASE / "actual-image-curvature-fourform-grade10-height-formula-v3.json"
OUT = BASE / "actual-image-curvature-fourform-grade10-remaining-height-independent-inventory-v1.json"


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    manifest = json.loads(MANIFEST.read_text())
    formula = json.loads(FORMULA.read_text())
    assert manifest["passed"] and formula["passed"]
    sources = manifest["ordered_columns"]
    assert len(sources) == 38
    heights = defaultdict(list)
    for index, source in enumerate(sources):
        q, d, explicit = source["q"], source["formal_degree"], source["s_power"]
        assert d % 2 == 0
        blocks = []
        for radical_degree in range(17):
            twice_order = q - 1 + radical_degree - d // 2
            if twice_order % 2:
                continue
            order = twice_order // 2
            if order < explicit:
                continue
            height = radical_degree + 2 * order
            blocks.append((height, radical_degree, order))
            heights[height].append({"source_index": index, "radical_degree": radical_degree,
                                    "s_order": order})
        assert blocks and blocks[0][0] == source["first_height"]
        assert all(blocks[i + 1][0] - blocks[i][0] == 4 for i in range(len(blocks) - 1))
    counts = {str(h): len(heights[h]) for h in sorted(heights)}
    assert counts["12"] == 21 and max(heights) == 40
    h12 = heights[12]
    distribution = dict(sorted(Counter(x["radical_degree"] for x in h12).items()))
    assert distribution == {2: 1, 4: 2, 6: 6, 8: 9, 10: 3}
    assert sorted(heights) == list(range(0, 41, 2))
    report = {
        "schema": "p06-grade10-remaining-height-independent-inventory-v1",
        "passed": True, "source_dimension": 38,
        "generic_block_count_by_height": counts,
        "h12_candidate_blocks": h12,
        "h12_radical_degree_distribution": {str(k): v for k, v in distribution.items()},
        "max_generic_height": 40,
        "bindings": {str(p.relative_to(ROOT)): sha(p) for p in (MANIFEST, FORMULA)},
        "scope": "Independent finite arithmetic inventory of all fixed radical-degree boost blocks for the complete 38-channel grade10 source manifest. Counts are generic possible blocks, not assertions of nonzero filtered jets or selector rank. At h12 there are 21 candidate blocks, and no source block occurs above h40.",
    }
    assert not OUT.exists()
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))


if __name__ == "__main__":
    main()
