#!/usr/bin/env python3
"""Independent exact post-h13 h15 formal source-jet compression replay."""
from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path

from p06_grade12_post_h13_nonnull_image_independent_audit import kernel, rank, row, read

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
STEM = "actual-image-curvature-fourform-grade12-"
PRIMARY = P06 / f"{STEM}h15-source-jet-compression.json"
MANIFEST = P06 / f"{STEM}h15-eleven-formal-source-manifest.json"
FULL = P06 / f"{STEM}full29-stream-rank.json"
OUT = P06 / f"{STEM}h15-source-jet-independent-audit.json"
MASK = 66911616


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def formal(path):
    blob = path.read_bytes()
    assert blob[:8] == b"P06F14I1"
    count, = struct.unpack_from("<I", blob, 8)
    assert len(blob) == 12+12*count
    return dict(struct.unpack_from("<Iq", blob, 12+12*i) for i in range(count))


def main():
    primary = json.loads(PRIMARY.read_text())
    manifest = json.loads(MANIFEST.read_text())
    full = json.loads(FULL.read_text())
    assert not primary["passed"] and primary["scope"].startswith("RETRACTED")
    assert manifest["passed"] and full["passed"]
    assert len(manifest["entries"]) == 11
    for path, expected in primary["input_sha256"].items():
        assert sha(ROOT/path) == expected
    names = full["ordered_columns"]
    entries = manifest["entries"]
    assert [entry["name"] for entry in entries] == primary["source_names"]
    for entry in entries:
        path = ROOT/entry["formal_payload"]
        assert sha(path) == entry["formal_payload_sha256"]
        assert entry["height"] == entry["radical_degree"]+2*entry["s_order"] == 15
    h3 = read("h3-six-source-dual-target-preflight")["rows"]
    h5 = read("h5-seven-source-dual-target-preflight")["rows"]
    h7 = read("h7-twelve-source-dual-target-preflight")["rows"]
    h9 = read("h9-fourteen-source-dual-target-preflight")["rows"]
    h11 = read("h11-twelve-source-dual-target-preflight")["rows"]
    h11more = read("h11-additional-source-dual-target-preflight")["rows"]
    h13 = read("h13-thirteen-source-dual-target-preflight")["rows"]
    h13more = read("h13-additional-source-dual-target-preflight")["rows"]
    active = {"q2-theta16-00010", "q4-theta20-00010", "q6-theta24-00010",
              "q2-theta16-00010-extra", "q2-theta16-10100"}
    branches = {}
    for branch in ("plus", "minus"):
        source = full["branches"][branch]
        equations = [list(map(int, entry["row"])) for entry in source["C_witnesses"]]
        for i in (26, 27, 28):
            unit = [0]*29
            unit[i] = 1
            equations.append(unit)
        selected = (h3[:4]+h5[:3]+h7[:2]+h9[:2]+
                    [h11[1], h11more[0], h11more[2], h11more[3],
                     h13[2], h13more[0], h13more[1]])
        equations += [row(entry, names) for entry in selected]
        basis = kernel(equations, 29)
        assert len(basis) == 5
        matrix = [[vector[names.index(entry["name"])] for vector in basis]
                  for entry in entries]
        assert rank(matrix, 5) == 2
        assert len(kernel(matrix, 5)) == 3
        zeros = {entry["name"] for entry, vector in zip(entries, matrix) if not any(vector)}
        assert zeros == {entry["name"] for entry in entries}-active
        extra = matrix[primary["source_names"].index("q2-theta16-00010-extra")]
        source10100 = matrix[primary["source_names"].index("q2-theta16-10100")]
        geom = matrix[primary["source_names"].index("q2-theta16-00010")]
        branches[branch] = {"source_matrix_rank": 2, "kernel_dimension": 3,
                            "zero_high_hook_channels": sorted(zeros),
                            "q2_geometric_row": [str(x) for x in geom],
                            "q2_extra_row": [str(x) for x in extra],
                            "q2_10100_row": [str(x) for x in source10100]}
    payloads = {entry["name"]: formal(ROOT/entry["formal_payload"])
                for entry in entries if entry["name"] in
                {"q2-theta16-00010", "q2-theta16-00010-extra", "q2-theta16-10100",
                 "q4-theta20-00010"}}
    assert MASK not in payloads["q2-theta16-00010"]
    assert payloads["q2-theta16-00010-extra"].get(MASK) == -48
    assert payloads["q2-theta16-10100"].get(MASK) == -72
    assert len(payloads["q4-theta20-00010"]) == 4004
    for branch, item in branches.items():
        extra = list(map(int, item["q2_extra_row"]))
        hook = list(map(int, item["q2_10100_row"]))
        coefficient = -48*extra[2]-72*hook[2]
        assert coefficient != 0
        item["q2_extra_mask_projected_coefficient_basis2"] = str(coefficient)
        item["q2_extra_mask_plus_one_mutation_delta"] = str(extra[2])
    report = {
        "schema": "p06-grade12-h15-source-jet-independent-audit-v1",
        "passed": False,
        "arithmetic_replay_passed": True,
        "status": "RETRACTED_FOR_PHYSICAL_INFERENCE",
        "valid_physical_source_jet_inference": False,
        "valid_selector_inference": False,
        "branches": branches,
        "q2_extra_witness_mask": MASK,
        "q2_extra_mask_absent_from_geometric": True,
        "q2_extra_and_10100_mask_coefficients": [-48, -72],
        "primary_sha256": sha(PRIMARY),
        "manifest_sha256": sha(MANIFEST),
        "scope": "Exact rank two/kernel three for the saved eleven-channel coordinate projection and formal-mask witness only. The actual h15 filtered split-radical source jet is not evaluated here; rotor cancellation may make it zero. No physical source-jet, selector, or later-height inference.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+"\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
