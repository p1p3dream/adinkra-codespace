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
OUT = BASE / "actual-image-curvature-fourform-grade10-remaining-height-independent-inventory-v2.json"
OLD = BASE / "actual-image-curvature-fourform-grade10-remaining-height-independent-inventory-v1.json"
OLD_HIGH = BASE / "actual-image-curvature-fourform-grade10-high-height-residual-projection-audit-v1.json"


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
            # The complementary active exterior power must also fit in 16.
            if not 0 <= d - radical_degree <= 16:
                continue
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
    # Separate complementary-degree enumeration, rather than filtering the
    # same radical loop, detects an omitted active-exterior occupancy bound.
    check = defaultdict(list)
    for index, source in enumerate(sources):
        q, d, explicit = source["q"], source["formal_degree"], source["s_power"]
        for active_degree in range(17):
            radical_degree = d - active_degree
            if not 0 <= radical_degree <= 16:
                continue
            numerator = q - 1 + radical_degree - d // 2
            if numerator % 2:
                continue
            order = numerator // 2
            if order >= explicit:
                check[radical_degree + 2 * order].append((index, radical_degree, order))
    assert {h: sorted((x["source_index"], x["radical_degree"], x["s_order"])
                      for x in entries) for h, entries in heights.items()} == {
        h: sorted(entries) for h, entries in check.items()}
    counts = {str(h): len(heights[h]) for h in sorted(heights)}
    assert counts["12"] == 21 and max(heights) == 26
    h12 = heights[12]
    distribution = dict(sorted(Counter(x["radical_degree"] for x in h12).items()))
    assert distribution == {2: 1, 4: 2, 6: 6, 8: 9, 10: 3}
    assert sorted(heights) == list(range(0, 27, 2))
    assert {str(h): counts[str(h)] for h in range(16, 27, 2)} == {
        "16": 20, "18": 16, "20": 18, "22": 13, "24": 12, "26": 6}
    report = {
        "schema": "p06-grade10-remaining-height-independent-inventory-v2",
        "passed": True, "source_dimension": 38,
        "generic_block_count_by_height": counts,
        "h12_candidate_blocks": h12,
        "h12_radical_degree_distribution": {str(k): v for k, v in distribution.items()},
        "max_generic_height": 26,
        "independent_active_degree_enumeration_equal": True,
        "supersedes_invalid_receipts": {str(p.relative_to(ROOT)): sha(p) for p in (OLD, OLD_HIGH)},
        "bindings": {str(p.relative_to(ROOT)): sha(p) for p in (MANIFEST, FORMULA)},
        "scope": "Corrected independent finite arithmetic inventory with BOTH radical 0<=N<=16 and complementary active 0<=d-N<=16 exterior occupancy. Counts are generic possible blocks, not nonzero filtered jets or selector rank. At h12 there are 21 candidate blocks; no source block occurs above h26. Supersedes v1 and its high-height projection audit, which omitted the active occupancy bound and are invalid.",
    }
    assert not OUT.exists()
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))


if __name__ == "__main__":
    main()
