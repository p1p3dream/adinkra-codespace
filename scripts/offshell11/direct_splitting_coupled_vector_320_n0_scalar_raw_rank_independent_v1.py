#!/usr/bin/env python3
"""Independently replay the two-row raw rank witness without cached D entries."""

from __future__ import annotations

import hashlib
import itertools
import json
from functools import lru_cache
from pathlib import Path

import numpy as np

import direct_splitting_coupled_vector_320_gamma_trace_identity_v1 as operator
import vector_grade14_transverse_scalar_coordinate_charge_dual as split

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
SOURCE = BASE / "coupled_vector_320_n0_scalar_raw_rank_v1.json"
DERIVATIVE = BASE / "coupled_vector_320_physical_derivative_n0_join_v1.json"
OUT = BASE / "coupled_vector_320_n0_scalar_raw_rank_independent_v1.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    assert not OUT.exists()
    saved = json.loads(SOURCE.read_text())
    derivative = json.loads(DERIVATIVE.read_text())
    assert saved["passed"] and derivative["passed"]
    reverse, columns = split.read_join()
    transport = split.charge_dual()
    active = derivative["twice_physical_D_active_formal_mapping"]

    @lru_cache(maxsize=None)
    def derivative_entry(beta: int, physical84: int, physical128: int):
        canonical, transport_sign = transport[beta]
        formal, coefficient = active[canonical]
        total = (0, 0)
        for state, value in columns[44 + physical84].items():
            step, next_state = split.g_act(formal - 16, state)
            dual_value = reverse[128 + physical128].get(next_state)
            if step and dual_value:
                part = split.zmul(dual_value, value)
                total = split.zadd(total, (step * part[0], step * part[1]))
        return complex(transport_sign * coefficient * total[0],
                       transport_sign * coefficient * total[1])

    _, c, gamma, metric, dual = operator.frame()
    triples = list(itertools.combinations(range(9), 3))
    rows = []
    for flat in saved["rank_witness_flat_rows"]:
        axis, rem = divmod(flat, 32 * 128)
        alpha, physical128 = divmod(rem, 128)
        row = []
        for null_axis in (0, 1):
            value = 0j
            for physical84, triple in enumerate(triples):
                ext = (null_axis, *(x + 2 for x in triple))
                b = c.copy()
                for e in ext:
                    b = b @ gamma[e]
                raw = np.zeros((32, 32), dtype=np.complex128)
                if axis in ext:
                    position = ext.index(axis)
                    three = c.copy()
                    for e in ext[:position] + ext[position + 1:]:
                        three = three @ gamma[e]
                    raw = metric[axis] * (-1 if position & 1 else 1) * three
                projected_row = (11 * raw - 4 * dual[axis] @ b)[alpha]
                for beta, scalar in enumerate(projected_row):
                    if scalar:
                        value += scalar * derivative_entry(beta, physical84, physical128)
            assert value.real == int(value.real) and value.imag == int(value.imag)
            row.append([int(value.real), int(value.imag)])
        rows.append(row)
    assert rows == saved["rank_witness_matrix"]
    a, b = [complex(*x) for x in rows[0]]
    c0, d = [complex(*x) for x in rows[1]]
    determinant = a * d - b * c0
    assert [int(determinant.real), int(determinant.imag)] == saved["rank_witness_determinant"]
    assert determinant
    report = {
        "schema": "coupled-vector-320-n0-scalar-raw-rank-independent-v1",
        "passed": True,
        "rank_witness_flat_rows": saved["rank_witness_flat_rows"],
        "replayed_matrix": rows,
        "replayed_determinant": [int(determinant.real), int(determinant.imag)],
        "derivative_entries_evaluated_on_demand": derivative_entry.cache_info().misses,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (SOURCE, DERIVATIVE, split.JOIN, split.GAMMA,
                          Path(operator.__file__), Path(split.__file__), Path(__file__))},
        "boundary": "Independent two-row exact minor replay using direct Fock columns and direct 11u-4GammaB projection. It verifies raw special-fiber rank two, not the full null DVR kernel, Smith valuations, or irreducibility.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "determinant": report["replayed_determinant"],
                      "on_demand_derivatives": report["derivative_entries_evaluated_on_demand"]}))


if __name__ == "__main__":
    main()
