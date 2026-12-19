#!/usr/bin/env python3
"""Transport the two abstract scalar null legs through the orthonormal canary."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import direct_splitting_coupled_vector_320_source_spinor_factor_physical_v1 as source_frame


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
CANARY = BASE / "coupled_vector_320_fk_n0_scalar_canary_v1.json"
SOURCE = BASE / "coupled_vector_320_n0_source_physical_contraction_v1.json"
OUT = BASE / "coupled_vector_320_fk_n0_abstract_null_join_v1.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    assert not OUT.exists()
    canary = json.loads(CANARY.read_text())
    source = json.loads(SOURCE.read_text())
    assert canary["passed"] and source["passed"]
    assert source["null_leg_labels"] == [9, 10]
    frame = [[value for _, value in source_frame.choices(leg)]
             for leg in source["null_leg_labels"]]
    assert frame == [[1, 1], [1, -1]]
    matrix = [[complex(*z) for z in row] for row in
              canary["raw_coefficient_matrix"]]
    # Each abstract source has transverse coefficient -1/4. Retain the
    # integer numerator -1, with the common denominator four suppressed.
    joined = [[-sum(matrix[row][axis] * frame[col][axis]
                    for axis in range(2)) for col in range(2)]
              for row in range(2)]
    assert joined == [[4928j, 0j], [0j, 0j]]
    report = {
        "schema": "coupled-vector-320-fk-n0-abstract-null-join-v1",
        "passed": True,
        "abstract_source_null_legs": [9, 10],
        "orthonormal_null_change": frame,
        "transverse_contraction_numerator": -1,
        "transverse_contraction_denominator_suppressed": 4,
        "raw_joined_coefficient_numerators": [
            [[int(z.real), int(z.imag)] for z in row] for row in joined],
        "abstract_null_source_kernel_line": 10,
        "raw_joined_rank": 1,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (CANARY, SOURCE, Path(source_frame.__file__),
                          Path(__file__))},
        "boundary": "With the previously pinned null-vector change, the abstract degree-zero source line on null leg 10 has zero raw special-fiber 320 image, while line 9 does not. The null spinor/Clifford phase and common operator denominators still require the complete integral join. A special-fiber kernel vector need not lift to a regular-DVR solution, and no physical scalar readout or irreducibility follows.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "matrix": report["raw_joined_coefficient_numerators"]}))


if __name__ == "__main__":
    main()
