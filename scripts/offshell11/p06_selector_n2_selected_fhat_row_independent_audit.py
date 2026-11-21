#!/usr/bin/env python3
"""Independent full-column PBW support for two grade20 selector rows."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import p06_grade24_h3_f1_probe as pbw_api

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
OUT = BASE / "actual-image-selector-n2-selected-fhat-row-independent-audit.json"
ROWS = {26898: [(26898, 660), (38433, -660)],
        27070: [(27070, 660), (38635, -660)]}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    states, starts, sizes, offsets, matrix = pbw_api.load_pbw()
    results = {key: [] for key in ROWS}
    visited = 0
    for index, source in enumerate(states):
        for step in range(sizes[index]):
            visited += 1
            output_index = starts[index] + step
            output = states[output_index]
            if output not in results or abs(pbw_api.charge(output)) != 6:
                continue
            raw = matrix[offsets[index] + step]
            assert raw % 256 == 0
            coefficient = raw // 256 + (660 if output_index == index else 0)
            if coefficient:
                results[output].append((source, coefficient))
    assert results == ROWS
    receipt = {
        "schema": "p06-selector-n2-selected-fhat-row-independent-audit-v1",
        "passed": True,
        "visited_PBW_cells": visited,
        "full_input_support_by_output": {str(key): value for key, value in results.items()},
        "scope": "Exact full PBW input-row scan for two selected Fhat output rows. It validates the two-term row functional used by the N2 raw target-weight screen, not the N2 source conversion or selector conclusion.",
        "input_sha256": {str(pbw_api.PBW.relative_to(ROOT)): sha(pbw_api.PBW)},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), visited)


if __name__ == "__main__":
    main()
