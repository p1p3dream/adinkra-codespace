#!/usr/bin/env python3
"""Independent closed-form dual-three-form check of the two N0 scalar lines."""

from __future__ import annotations

import hashlib
import itertools
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
SOURCE = BASE / "coupled_vector_320_morita_source_scalar_n0_v1.json"
OUT = BASE / "coupled_vector_320_morita_source_scalar_n0_independent_v1.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    assert not OUT.exists()
    source = json.loads(SOURCE.read_text())
    assert source["passed"] and source["scalar_source_lines"] == 2
    expected = []
    for null_axis in (9, 10):
        line = {}
        for spatial in itertools.combinations(range(9), 3):
            dual = tuple(sorted(8 - axis for axis in spatial))
            coefficient = 1 if 4 in spatial else 2
            line[(spatial + (null_axis,), dual)] = coefficient
        expected.append(line)
    actual = []
    for basis in source["basis"]:
        line = {}
        for external_kind, external, physical_kind, physical, value in basis:
            assert external_kind == "form" and physical_kind == "84"
            key = (tuple(external), tuple(physical))
            assert key not in line
            line[key] = value
        actual.append(line)
    assert actual == expected
    wrong_metric = {key: 2 for key in expected[0]}
    assert wrong_metric != expected[0]
    report = {
        "schema": "coupled-vector-320-morita-source-scalar-n0-independent-v1",
        "passed": True,
        "scalar_lines": 2,
        "terms_per_line": 84,
        "dual_spatial_index_map": "i -> 8-i",
        "coefficient_rule": "2 without central zero-weight index 4, 1 with it",
        "wrong_flat_metric_detected": True,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (SOURCE, Path(__file__))},
        "boundary": "Closed-form abstract Spin9 invariant check, not a physical source-variance or coupled-operator check.",
    }
    OUT.write_text(json.dumps(report, sort_keys=True, indent=2) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "lines": 2, "terms_per_line": 84}))


if __name__ == "__main__":
    main()
