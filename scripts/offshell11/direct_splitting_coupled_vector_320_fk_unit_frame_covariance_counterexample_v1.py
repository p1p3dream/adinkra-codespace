#!/usr/bin/env python3
"""Expose the missing FK-to-unit derivative frame join by a Spin9 covariance test."""

from __future__ import annotations

import hashlib
import itertools
import json
import struct
from pathlib import Path

import numpy as np

import direct_splitting_coupled_vector_320_gamma_trace_identity_v1 as operator
import p06_grade24_h3_type768_physical_source as physical
import vector_grade14_transverse_scalar_coordinate_charge_dual as split

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
ACTIVE = BASE / "coupled_vector_320_active_derivative_84_to_128_v1.json"
DERIVATIVE = BASE / "coupled_vector_320_physical_derivative_n0_join_v1.json"
OUT = BASE / "coupled_vector_320_fk_unit_frame_covariance_counterexample_v1.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def lie_matrices(i: int, j: int, hp, reconstruct):
    vector = np.zeros((9, 9), dtype=np.int64)
    vector[i, j] = 2
    vector[j, i] = -2
    triples = list(itertools.combinations(range(9), 3))
    index = {triple: n for n, triple in enumerate(triples)}
    physical84 = np.zeros((84, 84), dtype=np.int64)
    for column, triple in enumerate(triples):
        for slot, old in enumerate(triple):
            for new in range(9):
                coefficient = vector[new, old]
                if not coefficient:
                    continue
                changed = triple[:slot] + (new,) + triple[slot + 1:]
                if len(set(changed)) < 3:
                    continue
                orientation = -1 if sum(changed[a] > changed[b]
                                        for a in range(3) for b in range(a + 1, 3)) & 1 else 1
                physical84[index[tuple(sorted(changed))], column] += orientation * coefficient
    physical128 = (np.kron(vector, np.eye(16, dtype=np.int64)) +
                   np.kron(np.eye(9, dtype=np.int64), hp[i] @ hp[j]))[:128] @ reconstruct
    return physical84, physical128


def main() -> None:
    assert not OUT.exists()
    assert sha(physical.PHYS) == physical.PHYS_SHA
    assert sha(physical.REPS) == physical.REPS_SHA
    active = json.loads(ACTIVE.read_text())
    derivative = json.loads(DERIVATIVE.read_text())
    assert active["passed"] and derivative["passed"]
    mapping = derivative["twice_physical_D_active_formal_mapping"]
    unit_d = np.zeros((32, 84, 128), dtype=np.complex128)
    for generator, source, target, real, imag in active["entries"]:
        for beta, (formal, coefficient) in enumerate(mapping):
            if formal == generator + 16:
                unit_d[beta, source, target] += coefficient * complex(real, imag)
    transport = split.charge_dual()
    charged_d = np.stack([sign * unit_d[beta] for beta, sign in transport])
    p = np.array(struct.unpack_from("<11264b", physical.PHYS.read_bytes(), 16392),
                 dtype=np.int64).reshape(11, 32, 32)
    hp = p[2:11, 16:, 16:]
    reps = np.array(struct.unpack_from("<149248i", physical.REPS.read_bytes(), 2120),
                    dtype=np.int64).reshape(583, 256)
    reconstruct = np.array([reps[231 + (v + 2) * 32 + (a + 16), 128:256]
                            for v in range(9) for a in range(16)])
    assert np.array_equal(reconstruct[:128], np.eye(128))
    _, _, gamma, _, _ = operator.frame()
    results = []
    for i, j in ((0, 1), (0, 2)):
        h84, h128 = lie_matrices(i, j, hp, reconstruct)
        spinor = gamma[2 + i] @ gamma[2 + j]
        for name, d, sign in (("unit", unit_d, -1), ("charged", charged_d, 1)):
            lhs = (np.einsum("ar,pir->pia", h128, d) -
                   np.einsum("pjr,ji->pir", d, h84))
            rhs = np.einsum("pq,qir->pir", spinor, d)
            residual = lhs + sign * rhs
            nonzero = np.argwhere(residual)
            first = None
            if len(nonzero):
                coord = tuple(int(x) for x in nonzero[0])
                value = residual[coord]
                assert value.real == int(value.real) and value.imag == int(value.imag)
                first = [*coord, int(value.real), int(value.imag)]
            results.append({"plane": [i, j], "derivative_frame": name,
                            "residual_nonzero_cells": int(len(nonzero)),
                            "first_nonzero": first})
    assert all(item["residual_nonzero_cells"] == 0 for item in results
               if item["plane"] == [0, 1])
    assert all(item["residual_nonzero_cells"] > 0 for item in results
               if item["plane"] == [0, 2])
    report = {
        "schema": "coupled-vector-320-fk-unit-frame-covariance-counterexample-v1",
        "passed": True,
        "tests": results,
        "interpretation": "The proposed identity FK-active-state to unit-Fock derivative frame agrees on the first transverse plane but fails on the 0,2 plane. Consequently its coupled raw rank receipts are frame-mismatched diagnostics, not physical Spin9-equivariant matrix certificates.",
        "superseded_physical_claim_receipts": [
            "coupled_vector_320_n0_scalar_raw_rank_v1.json",
            "coupled_vector_320_n0_scalar_raw_rank_independent_v1.json"],
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (ACTIVE, DERIVATIVE, physical.PHYS, physical.REPS,
                          split.JOIN, split.GAMMA, Path(operator.__file__),
                          Path(split.__file__), Path(__file__))},
        "boundary": "Counterexample to this frame identification only. It does not refute the coupled parent or the abstract Clebsch bases, and it does not supply the corrected physical frame map.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "tests": results}))


if __name__ == "__main__":
    main()
