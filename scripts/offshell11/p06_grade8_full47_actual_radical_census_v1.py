#!/usr/bin/env python3
"""Audit actual low-radical rotor support for all 47 grade-eight source channels."""

import hashlib
import json
from pathlib import Path

import numpy as np

from p06_grade10_h12_full21_row0_2_dual_independent_v1 import formal_source
from p06_grade12_h15_h17_pair_rotor_independent_audit import selected_radical


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
MANIFEST = BASE / "actual-image-curvature-fourform-grade8-full47-source-manifest-v1.json"
GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
OUT = BASE / "actual-image-curvature-fourform-grade8-full47-actual-radical-census-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def old_first_height(item):
    q = item["primitive_q"]
    theta = item["theta"] - 4 * item["s_power"]
    free = 32 - theta
    for radical in range(17):
        if not 0 <= free - radical <= 16:
            continue
        numerator = q - 1 + radical - free // 2
        if numerator >= 0 and numerator % 2 == 0:
            return radical
    raise AssertionError("no old first height")


def main():
    assert not OUT.exists()
    manifest = json.loads(MANIFEST.read_text())
    assert manifest["passed"] and len(manifest["entries"]) == 47
    blob = GAMMA.read_bytes()
    assert blob[:8] == b"SQPGATE1"
    gamma = np.frombuffer(blob, dtype="<i2", count=11 * 32 * 32,
                          offset=72).astype(np.int64).reshape(11, 32, 32)
    h = np.eye(32, dtype=np.int64) + gamma[0] @ (gamma[1] + gamma[6])
    signs = [-int(h[16 + i, i]) for i in range(16)]
    rows = []
    for index, item in enumerate(manifest["entries"]):
        source = formal_source(dict(item, theta_degree=item["theta"]))
        assert source and all(mask.bit_count() == item["formal_degree"]
                              for mask in source)
        counts = {}
        for radical in (1, 3, 5, 7):
            if radical > item["formal_degree"]:
                counts[str(radical)] = 0
                continue
            report, _ = selected_radical(source, radical, signs)
            counts[str(radical)] = report["nonzero"]
        actual = next((radical for radical in (1, 3, 5, 7)
                       if counts[str(radical)]), None)
        rows.append({"source_index": index,
                     "q": item["q"], "primitive_q": item["primitive_q"],
                     "s_power": item["s_power"],
                     "formal_degree": item["formal_degree"],
                     "formal_support": len(source),
                     "old_assigned_first_height": old_first_height(item),
                     "actual_first_nonzero_radical_up_to_7": actual,
                     "radical_support_counts": counts})
        print(index, old_first_height(item), actual, counts, flush=True)
    result = {
        "schema": "p06-grade8-full47-actual-radical-census-v1",
        "passed": True,
        "source_channels": len(rows),
        "rows": rows,
        "old_assignment_mismatches_up_to_7": [row["source_index"] for row in rows
            if row["actual_first_nonzero_radical_up_to_7"] is not None
            and row["actual_first_nonzero_radical_up_to_7"] != row["old_assigned_first_height"]],
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (MANIFEST, GAMMA, Path(__file__))},
        "scope": "Pair-factorized exact support census at radicals 1, 3, 5 and 7 for all 47 grade-eight source channels. This identifies invalid first-height labels; it does not evaluate Fhat target rows, corrections or selector ranks.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), result["old_assignment_mismatches_up_to_7"])


if __name__ == "__main__":
    main()
