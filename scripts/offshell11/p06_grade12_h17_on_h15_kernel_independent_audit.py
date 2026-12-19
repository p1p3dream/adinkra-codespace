#!/usr/bin/env python3
"""Independent exact h17 source-jet injectivity on the h15 kernel."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

from p06_grade12_post_h13_nonnull_image_independent_audit import kernel, rank, row, read
from p06_grade12_h15_source_jet_independent_audit import formal

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
STEM = "actual-image-curvature-fourform-grade12-"
PRIMARY = P06 / f"{STEM}h17-on-h15-kernel-source-jet.json"
H15 = P06 / f"{STEM}h15-source-jet-compression.json"
M15 = P06 / f"{STEM}h15-eleven-formal-source-manifest.json"
M17 = P06 / f"{STEM}h17-eleven-formal-source-manifest.json"
FULL = P06 / f"{STEM}full29-stream-rank.json"
OUT = P06 / f"{STEM}h17-on-h15-kernel-independent-audit.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def det3(a):
    return (a[0][0]*(a[1][1]*a[2][2]-a[1][2]*a[2][1])
            -a[0][1]*(a[1][0]*a[2][2]-a[1][2]*a[2][0])
            +a[0][2]*(a[1][0]*a[2][1]-a[1][1]*a[2][0]))


def main():
    primary = json.loads(PRIMARY.read_text())
    h15 = json.loads(H15.read_text())
    m15 = json.loads(M15.read_text())
    m17 = json.loads(M17.read_text())
    full = json.loads(FULL.read_text())
    assert not primary["passed"] and primary["scope"].startswith("RETRACTED")
    assert not h15["passed"] and h15["scope"].startswith("RETRACTED")
    assert m15["passed"] and m17["passed"] and full["passed"]
    assert len(m15["entries"]) == len(m17["entries"]) == 11
    for path, expected in primary["input_sha256"].items():
        assert sha(ROOT/path) == expected
    names = full["ordered_columns"]
    h3 = read("h3-six-source-dual-target-preflight")["rows"]
    h5 = read("h5-seven-source-dual-target-preflight")["rows"]
    h7 = read("h7-twelve-source-dual-target-preflight")["rows"]
    h9 = read("h9-fourteen-source-dual-target-preflight")["rows"]
    h11 = read("h11-twelve-source-dual-target-preflight")["rows"]
    h11more = read("h11-additional-source-dual-target-preflight")["rows"]
    h13 = read("h13-thirteen-source-dual-target-preflight")["rows"]
    h13more = read("h13-additional-source-dual-target-preflight")["rows"]
    selected = (h3[:4]+h5[:3]+h7[:2]+h9[:2]+
                [h11[1], h11more[0], h11more[2], h11more[3],
                 h13[2], h13more[0], h13more[1]])
    branches = {}
    pivot_names = ("q1-theta14-00100-extra", "q3-theta18-00100-extra",
                   "q3-theta18-20100-copy1")
    for branch in ("plus", "minus"):
        equations = [list(map(int, entry["row"]))
                     for entry in full["branches"][branch]["C_witnesses"]]
        for i in (26, 27, 28):
            unit = [0]*29
            unit[i] = 1
            equations.append(unit)
        equations += [row(entry, names) for entry in selected]
        post13 = kernel(equations, 29)
        assert len(post13) == 5
        h15matrix = [[vector[names.index(entry["name"])] for vector in post13]
                     for entry in m15["entries"]]
        assert rank(h15matrix, 5) == 2
        h15kernel = kernel(h15matrix, 5)
        assert len(h15kernel) == 3
        h17matrix = [[sum(post13[j][names.index(entry["name"])]*coordinate[j]
                          for j in range(5)) for coordinate in h15kernel]
                     for entry in m17["entries"]]
        assert rank(h17matrix, 3) == 3
        combined = h15matrix + [[vector[names.index(entry["name"])] for vector in post13]
                                for entry in m17["entries"]]
        assert rank(combined, 5) == 5
        lookup = {entry["name"]: row for entry, row in zip(m17["entries"], h17matrix)}
        minor = det3([lookup[name] for name in pivot_names])
        assert minor != 0
        branches[branch] = {"post_h13_source_dimension": 5,
                            "h15_source_rank": 2,
                            "h15_kernel_dimension": 3,
                            "h17_rank_on_h15_kernel": 3,
                            "joint_h15_h17_source_rank": 5,
                            "selected_three_source_minor": str(minor),
                            "h17_matrix_on_independent_h15_kernel": [[str(x) for x in line]
                                                                    for line in h17matrix]}
    payloads = {}
    for entry in m17["entries"]:
        path = ROOT/entry["formal_payload"]
        assert sha(path) == entry["formal_payload_sha256"]
        assert entry["height"] == entry["radical_degree"]+2*entry["s_order"] == 17
        if entry["name"] in pivot_names:
            payloads[entry["name"]] = formal(path)
    q1, q3extra, q3copy = (payloads[name] for name in pivot_names)
    assert len(q1) == len(q3extra) == 275808
    assert len(q3copy) == 135558
    assert next(mask for mask in sorted(set(q3copy)-set(q3extra)) if q3copy[mask]) == 98236800
    assert q3copy[98236800] == 65
    report = {
        "schema": "p06-grade12-h17-on-h15-kernel-independent-audit-v1",
        "passed": False,
        "arithmetic_replay_passed": True,
        "status": "RETRACTED_FOR_PHYSICAL_INFERENCE",
        "valid_physical_source_jet_inference": False,
        "valid_selector_inference": False,
        "branches": branches,
        "pivot_formal_source_independence": {
            "q1_extra_degree": 18, "q3_extra_and_copy_degree": 14,
            "q3_copy_mask_outside_extra": 98236800,
            "q3_copy_mask_coefficient": 65,
        },
        "primary_sha256": sha(PRIMARY),
        "h15_independent_sha256": sha(P06/f"{STEM}h15-source-jet-independent-audit.json"),
        "scope": "Joint injectivity of saved h15/h17 channel-coordinate matrices only. This does not evaluate the actual filtered split-radical jets, and the h15 physical jet may vanish after rotor cancellation. No physical source-jet or selector inference.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+"\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
