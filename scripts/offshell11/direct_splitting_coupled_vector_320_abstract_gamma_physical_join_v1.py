#!/usr/bin/env python3
"""Bind the abstract Spin9 gamma trace to the pinned physical 11D gamma frame."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import p06_grade24_h3_type768_highest_gate as physical

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
ABSTRACT = BASE / "coupled_vector_320_abstract_spin9_gamma_v1.json"
OUT = BASE / "coupled_vector_320_abstract_gamma_physical_join_v1.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    assert not OUT.exists()
    abstract = json.loads(ABSTRACT.read_text())
    assert abstract["passed"]
    matrix = [[[0 for _ in range(16)] for _ in range(16)] for _ in range(9)]
    for v, input_spinor, output_spinor, value in abstract["nonzero_gamma_entries"]:
        matrix[v][output_spinor][input_spinor] = value
    gamma = physical.read_gamma()
    phase, _ = physical.phase_adapter(gamma)
    checks = 0
    for v in range(9):
        for input_spinor in range(16):
            for output_spinor in range(16):
                actual = (phase[input_spinor] *
                          gamma[physical.PHYSICAL_GAMMA_INDEX[v]][output_spinor][input_spinor] *
                          phase[output_spinor])
                assert actual == matrix[v][output_spinor][input_spinor]
                checks += 1
    mutated_phase = list(phase)
    mutated_phase[0] *= -1
    assert any((mutated_phase[a] *
                gamma[physical.PHYSICAL_GAMMA_INDEX[v]][b][a] * mutated_phase[b]) !=
               matrix[v][b][a]
               for v in range(9) for a in range(16) for b in range(16))
    report = {
        "schema": "coupled-vector-320-abstract-gamma-physical-join-v1",
        "passed": True,
        "matrix_cells_checked": checks,
        "nonzero_cells": len(abstract["nonzero_gamma_entries"]),
        "physical_over_abstract_scale": 1,
        "spinor_phase": list(phase),
        "one_phase_mutation_detected": True,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (ABSTRACT, physical.GAMMA, Path(physical.__file__), Path(__file__))},
        "boundary": "Exact transverse gamma-trace frame join only. It does not bind the full coupled D action, null legs, source/target Clebsch, or image Smith lattice.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "cells": checks, "nonzero": report["nonzero_cells"]}))


if __name__ == "__main__":
    main()
