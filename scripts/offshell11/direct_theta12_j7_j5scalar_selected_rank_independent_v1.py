#!/usr/bin/env python3
"""Independent exact rank replay of the bounded j7 two-source screen."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
PRODUCER = BASE / "theta12_j7_j5scalar_selected_rank_v1.json"
PHYSICAL = BASE / "theta11_j7_theta12_k8_swap_canary_independent_v1.json"
OUT = BASE / "theta12_j7_j5scalar_selected_rank_independent_v1.json"


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def rank(columns):
    echelon = {}
    for source in columns:
        vector = list(source)
        for pivot in sorted(echelon):
            if vector[pivot]:
                factor = vector[pivot]
                vector = [x - factor * y for x,y in zip(vector,echelon[pivot])]
        pivot = next((i for i,x in enumerate(vector) if x), None)
        if pivot is not None:
            scale = vector[pivot]
            echelon[pivot] = [x/scale for x in vector]
    return len(echelon)


def main():
    assert not OUT.exists()
    producer = json.loads(PRODUCER.read_text())
    assert producer["passed"]
    masks = producer["target_masks"]
    assert len(masks) == 12
    for name,digest in producer["bindings"].items():
        assert sha(ROOT/name) == digest
    corrections = []
    sources = []
    paths = [PRODUCER, PHYSICAL]
    for kind, starts, counts, destination in (
        ("correction", [0,8,16,24,32,40], [8,8,8,8,8,7], corrections),
        ("source", [0], [2], sources),
    ):
        for start,count in zip(starts,counts):
            path = BASE/f"theta12_j7_j5scalar_{kind}_copy{start:02d}_{count:02d}_v1.json"
            paths.append(path)
            data = json.loads(path.read_text())
            assert data["passed"] and data["start"] == start and data["count"] == count
            assert data["target_masks"] == masks
            for name,digest in data["bindings"].items():
                assert sha(ROOT/name) == digest
            for response in data["responses"]:
                col = [Fraction(*value) for pair in response for value in pair]
                assert len(col) == 24
                destination.append(col)
    assert len(corrections) == 47 and len(sources) == 2
    rc = rank(corrections)
    rs = rank(sources)
    rjoin = rank(corrections+sources)
    assert (rc,rs,rjoin) == (11,2,11)
    assert producer["j5_scalar_two_source_minor"][1] == 7
    assert json.loads(PHYSICAL.read_text())["passed"]
    report = {
        "schema": "direct-theta12-j7-j5scalar-selected-rank-independent-v1",
        "passed": True,
        "selected_masks": 12,
        "correction_84n_columns": 47,
        "correction_rank": rc,
        "two_displayed_source_rank": rs,
        "joint_rank": rjoin,
        "selected_source_quotient_rank": rjoin-rc,
        "physical_j7_target_swap_canary_bound": True,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in paths},
        "scope": "Exact rational rank replay of twelve selected j7 masks, two displayed j5-scalar source responses and all47 k7/84n correction copies. Joint rank equals correction rank, so this selected screen gives no obstruction. Full42 source space, other k7 branches/rows and lift remain open."
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+"\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
