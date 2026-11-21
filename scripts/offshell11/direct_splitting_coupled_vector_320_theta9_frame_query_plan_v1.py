#!/usr/bin/env python3
"""Expand the full invariant theta-nine frame into targeted physical cells."""

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
FRAME = BASE / "coupled_vector_320_theta9_full_invariant_frame_v1.json"
PAIRING = BASE / "theta9_w320_dual_pairing.json"
OUT = BASE / "coupled_vector_320_theta9_frame_query_plan_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    frame, pairing = json.loads(FRAME.read_text()), json.loads(PAIRING.read_text())
    assert frame["passed"] and pairing["passed"]
    rows, cells = [], set()
    by_grade = []
    for grade in range(10):
        before = len(rows)
        for sector in frame["sectors"]:
            if sector["radical_degree"] != grade:
                continue
            covectors = pairing["highest_covectors"][sector["target_type"]]["covector_rows"]
            for spin_copy, covector in enumerate(covectors):
                for pivot in sector["exterior_pivot_rows"]:
                    mask = pivot["physical_mask"]
                    rows.append({"radical_degree": grade,
                                 "target_type": sector["target_type"],
                                 "spin_copy": spin_copy,
                                 "exterior_copy": pivot["copy"],
                                 "physical_mask": mask,
                                 "physical_phase": pivot["physical_phase"],
                                 "covector": covector})
                    for flat, *_ in covector:
                        cells.add((mask, flat))
        by_grade.append(len(rows) - before)
    assert len(rows) == 660
    assert by_grade == [6, 28, 60, 100, 136, 136, 100, 60, 28, 6]
    assert len(cells) == 2412
    result = {
        "schema": "coupled-vector-320-theta9-frame-query-plan-v1",
        "passed": True,
        "invariant_target_rows": len(rows),
        "unique_physical_target_cells": len(cells),
        "rows_by_radical_grade": by_grade,
        "rows": rows,
        "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in (FRAME, PAIRING)},
        "boundary": "Targeted query manifest for invariant theta-nine tests only. No source, defect, or correction value has been evaluated.",
    }
    OUT.write_text(json.dumps(result, sort_keys=True, separators=(",", ":")) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT), len(rows), len(cells))


if __name__ == "__main__":
    main()
