#!/usr/bin/env python3
"""Exact pair-factorized q2 N7 source test on one post-h5 basis vector."""
from __future__ import annotations

import hashlib
import json
import struct
from collections import defaultdict
from pathlib import Path

from p06_grade12_h5_post_h13_target_independent_audit import local_options, read_payload, transform
from p06_grade12_h15_h17_pair_rotor_independent_audit import P06, ROOT, source


OUT = P06 / "actual-image-curvature-fourform-grade12-h7-post-h5-q2-n7-pair-factorized-audit.json"
PAYLOAD = P06 / "actual-image-curvature-fourform-grade12-h7-post-h5-q2-n7-basis2-split-numerator.bin"
OPTIONS = P06 / "actual-image-curvature-fourform-grade12-h7-source-inverse-options.bin"
MANIFEST = P06 / "actual-image-curvature-fourform-grade12-h7-twelve-source-manifest.json"
SOURCES = (
    ("q2-theta16-00010", -573510017,
     "actual-image-curvature-fourform-grade12-q2-theta16-00010-common-formal-bridge.bin"),
    ("q2-theta16-00010-extra", -8695908,
     "actual-image-curvature-fourform-grade12-q2-theta16-00010-extra-common-formal.bin"),
    ("q2-theta16-10100", 1534572,
     "actual-image-curvature-fourform-grade12-q2-theta16-10100-common-formal.bin"),
)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    manifest = json.loads(MANIFEST.read_text())
    assert manifest["passed"]
    entries = {entry["name"]: entry for entry in manifest["entries"]}
    options = local_options(OPTIONS)
    combined = defaultdict(int)
    source_reports = []
    for name, coefficient, filename in SOURCES:
        entry = entries[name]
        assert entry["radical_degree"] == 7 and entry["formal_degree"] == 16
        formal_path = P06 / filename
        assert sha(formal_path) == entry.get("formal_payload_sha256", entry["payload_sha256"]) if "formal_payload_sha256" in entry else True
        formal = source(formal_path)
        for mask, value in formal.items():
            combined[mask] += coefficient * value
        source_reports.append({"name": name, "coefficient": coefficient,
                               "formal_support": len(formal), "formal_sha256": sha(formal_path)})
        print(name, len(formal), flush=True)
    combined = {mask: value for mask, value in combined.items() if value}
    output, stats = transform(combined, options, 7)
    # The common physical parameter A'=w1∧B gives i_p A'=B/2. The
    # transformed integer numerator therefore has one common factor two.
    assert all(value % 2 == 0 for value in output.values())
    actual = {mask: value // 2 for mask, value in output.items()}
    if actual:
        PAYLOAD.write_bytes(b"P06F14O1" + struct.pack("<I", len(actual)) +
                            b"".join(struct.pack("<Iq", mask, value)
                                     for mask, value in sorted(actual.items())))
    geo_name = SOURCES[0][0]
    geo_formal = source(P06 / SOURCES[0][2])
    geo_rotated, geo_stats = transform(geo_formal, options, 7)
    geo_saved = read_payload(ROOT / entries[geo_name]["payload"], b"P06H12J7")
    assert geo_rotated == {mask: 2*value for mask, value in geo_saved.items()}
    report = {
        "schema": "p06-grade12-h7-post-h5-q2-n7-pair-factorized-audit-v1",
        "passed": True,
        "source_basis_vector": 2,
        "source_reports": source_reports,
        "combined_formal_support": len(combined),
        "combined_n7_numerator": stats,
        "combined_actual_n7_split_support": len(actual),
        "combined_actual_n7_split_zero": not actual,
        "first_actual_split_cell": [*min(actual.items())[0:1], actual[min(actual)]] if actual else None,
        "actual_split_payload": str(PAYLOAD.relative_to(ROOT)) if actual else None,
        "actual_split_payload_sha256": sha(PAYLOAD) if actual else None,
        "geometric_bridge_all_cell_equal": True,
        "geometric_bridge_support": geo_stats["output_terms"],
        "scope": "Exact pair-factorized q2 radical-N7 split source on one post-h5 basis vector. It does not test q4 N5, q6 N3, q8 N1, the full h7 target, or h6 corrections.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (MANIFEST, OPTIONS, *(P06 / item[2] for item in SOURCES))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), len(actual), flush=True)


if __name__ == "__main__":
    main()
