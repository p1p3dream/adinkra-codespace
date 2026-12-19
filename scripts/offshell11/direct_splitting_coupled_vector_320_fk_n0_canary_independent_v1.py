#!/usr/bin/env python3
"""Replay one FK-frame scalar canary cell from Fock columns, without cached D."""

from __future__ import annotations

import hashlib
import itertools
import json
import struct
from functools import lru_cache
from pathlib import Path

import numpy as np

import direct_splitting_coupled_vector_320_gamma_trace_identity_v1 as operator
import p06_grade24_h3_type768_highest_gate as spinor
import p06_grade24_h3_type768_physical_source as physical
import vector_grade14_transverse_scalar_coordinate_charge_dual as fock


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
CANARY = BASE / "coupled_vector_320_fk_n0_scalar_canary_v1.json"
FK = ROOT / "results/constrained_construction_fock256_join_v1/normal.json.bin"
OUT = BASE / "coupled_vector_320_fk_n0_canary_independent_v1.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    assert not OUT.exists()
    assert json.loads(CANARY.read_text())["passed"]
    reverse, columns = fock.read_join()
    rotor = np.frombuffer(FK.read_bytes(), dtype="<i8", count=2048,
                          offset=176).reshape(32, 32, 2)
    r = rotor[..., 0] + 1j * rotor[..., 1]
    n = 2 * np.linalg.inv(r)
    assert np.array_equal(n, np.rint(n.real) + 1j * np.rint(n.imag))
    raw_s = np.array(struct.unpack_from("<2048i", physical.PHYS.read_bytes(), 8))
    raw_s = raw_s.reshape(32, 32, 2)
    raw_s = raw_s[..., 0] + 1j * raw_s[..., 1]
    g = np.array(spinor.read_gamma())
    s = (g[1] - g[6]) @ raw_s
    q = s @ n[16:, :].T

    @lru_cache(maxsize=None)
    def action(generator: int, source: int, target: int) -> complex:
        value = 0j
        for state, coefficient in columns[44 + source].items():
            step, next_state = fock.g_act(generator, state)
            dual = reverse[128 + target].get(next_state)
            if step and dual:
                part = fock.zmul(dual, coefficient)
                value += step * complex(*part)
        return value

    _, c, gamma, metric, dual = operator.frame()
    axis, alpha, physical128 = 2, 16, 0
    triples = list(itertools.combinations(range(9), 3))
    results = []
    contributions = []
    for null_leg in (0, 1):
        total = 0j
        for source, triple in enumerate(triples):
            ext = (null_leg, *(x + 2 for x in triple))
            b = c.copy()
            for a in ext:
                b = b @ gamma[a]
            raw = np.zeros((32, 32), dtype=np.complex128)
            if axis in ext:
                pos = ext.index(axis)
                three = c.copy()
                for a in ext[:pos] + ext[pos + 1:]:
                    three = three @ gamma[a]
                raw = metric[axis] * (-1 if pos & 1 else 1) * three
            row = (11 * raw - 4 * dual[axis] @ b)[alpha]
            for beta, coefficient in enumerate(row):
                if not coefficient:
                    continue
                for generator in range(16):
                    frame = q[beta, generator]
                    if frame:
                        part = coefficient * frame * action(
                            generator, source, physical128)
                        if part:
                            total += part
                            contributions.append((null_leg, source, beta,
                                                  generator, part))
        results.append(total)
    assert results == [39424j, 39424j]
    assert all(z.real == int(z.real) and z.imag == int(z.imag)
               for z in results)
    assert action.cache_info().misses > 0
    report = {
        "schema": "coupled-vector-320-fk-n0-canary-independent-v1",
        "passed": True,
        "raw_tensor_cell": [axis, alpha, physical128],
        "orthonormal_null_leg_values": [[int(z.real), int(z.imag)] for z in results],
        "nonzero_direct_fock_contributions": len(contributions),
        "direct_fock_actions_evaluated": action.cache_info().misses,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (CANARY, FK, physical.PHYS, fock.JOIN, fock.GAMMA,
                          Path(operator.__file__), Path(spinor.__file__),
                          Path(fock.__file__), Path(__file__))},
        "boundary": "Independent one-cell replay of the raw degree-zero canary, using direct archived Fock columns rather than the cached active derivative payload. It does not independently certify every tensor cell, a DVR valuation, or irreducibility.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "values": report["orthonormal_null_leg_values"],
                      "actions": report["direct_fock_actions_evaluated"]}))


if __name__ == "__main__":
    main()
