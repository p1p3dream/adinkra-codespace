#!/usr/bin/env python3
"""Bounded exact h4 right-Q target screen on the three geometric lines."""
from __future__ import annotations

import hashlib
import json
import struct
from fractions import Fraction
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as base
from p06_curvature_fourform_grade24_selector_weight_preflight import form_source, sign, wedge_l
from p06_grade22_common_parameter_selector_preflight import right_ftr

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
JOIN = BASE / "actual-image-curvature-fourform-grade18-full-eight-stream-rank.json"
JETS = BASE / "actual-image-curvature-fourform-grade18-geometric-common-parameter-jets.json"
OUT = BASE / "actual-image-curvature-fourform-grade18-geometric-h4-preflight.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def lift(source: dict[int, int], power: int) -> dict[int, int]:
    for step in range(1, power + 1):
        source = wedge_l(source, step)
    return source


def rotor_transform(source: dict[int, int], rotor: np.ndarray, scale: int) -> dict[int, int]:
    output = {}
    for mask, coefficient in source.items():
        degree = mask.bit_count()
        assert degree % 2 == 0 and degree <= 12 and scale % (1 << (degree // 2)) == 0
        state = {0: coefficient * (scale >> (degree // 2))}
        for old in range(32):
            if not mask >> old & 1:
                continue
            options = [(new, int(rotor[new, old])) for new in range(32) if rotor[new, old]]
            assert len(options) == 2
            next_state = {}
            for word, value in state.items():
                for new, factor in options:
                    if word >> new & 1:
                        continue
                    parity = -1 if (word >> (new + 1)).bit_count() & 1 else 1
                    target = word | (1 << new)
                    next_state[target] = next_state.get(target, 0) + value * factor * parity
            state = {mask: value for mask, value in next_state.items() if value}
        for target, value in state.items():
            output[target] = output.get(target, 0) + value
    return {mask: value for mask, value in output.items() if value}


def rank(rows):
    basis = []
    witnesses = []
    for key, values in sorted(rows.items()):
        row = [Fraction(x) for x in values]
        for pivot, normalized in basis:
            factor = row[pivot]
            if factor:
                row = [x - factor * y for x, y in zip(row, normalized)]
        pivot = next((i for i, value in enumerate(row) if value), None)
        if pivot is not None:
            factor = row[pivot]
            basis.append((pivot, [x / factor for x in row]))
            witnesses.append([*key, values])
    return len(basis), witnesses


def main() -> None:
    join = json.loads(JOIN.read_text())
    jets = json.loads(JETS.read_text())
    assert join["passed"] and jets["passed"]
    kernel = join["branches"]["plus"]["integer_kernel_basis"]
    assert len(kernel) == 5 and all(kernel[i][6] == kernel[i][7] == 0 for i in range(3))
    gb = base.GAMMA.read_bytes()
    gamma = np.frombuffer(gb, dtype="<i2", count=11 * 32 * 32,
                          offset=72).astype(np.int64).reshape(11, 32, 32)
    charge = np.zeros((32, 32), dtype=np.int64)
    for a in range(32):
        charge[a, 31 - a] = sign(a)
    v4 = form_source(gamma, charge, (6, 7, 8, 9), 16)
    sources = [lift(v4, 4), lift(v4, 2), v4]
    assert [len(x) for x in sources] == [1001, 91, 1]
    forward = np.eye(32, dtype=np.int64) + gamma[0] @ (gamma[1] + gamma[6])
    unit = [rotor_transform(source, forward, 64) for source in sources]
    assert [len(x) for x in unit] == [4004, 364, 4]
    pbw = base.load_pbw()
    inverse = {state: index for index, state in enumerate(pbw[0])}
    inputs = list(range(54723, 54827)) + list(range(5856, 5920))
    rows = {}
    for index in inputs:
        outputs = []
        for source in unit:
            _, output, _, _ = right_ftr(source, index, pbw, inverse)
            outputs.append(output)
        for target in set().union(*(set(x) for x in outputs)):
            values = [output.get(target, 0) for output in outputs]
            # Source positions 1,3,5 in the eight-column order.
            geometric = [sum(kernel[j][source_index] * values[i]
                             for i, source_index in enumerate((1, 3, 5)))
                         for j in range(3)]
            rows[(index, target)] = geometric
    measured_rank, witness = rank(rows)
    assert measured_rank == 2
    assert len(inputs) == 168
    assert rows[(54817, 26898)] == [-12148899840, -94206689280, 58279034880]
    assert rows[(5864, 27070)] == [13073448960, 83501383680, -48603709440]
    candidate = (-1176, 701, 888)
    assert all(sum(values[i] * candidate[i] for i in range(3)) == 0 for values in rows.values())
    receipt = {
        "schema": "p06-grade18-geometric-h4-preflight-v1", "passed": True,
        "common_parameter": jets["parameter"],
        "right_Q_order": "Fhat left times T times radical right",
        "common_unit_rotor_scale": 64, "source_unit_terms": [len(x) for x in unit],
        "fock_input_states_checked": len(inputs), "nonzero_target_rows": len(rows),
        "measured_rank_on_tested_blocks": measured_rank,
        "rank_witnesses": witness,
        "tested_block_kernel": candidate,
        "canary_rows": {"54817_to_26898": rows[(54817, 26898)],
                        "5864_to_27070": rows[(5864, 27070)]},
        "input_sha256": {str(p.relative_to(ROOT)): sha(p)
                         for p in (JOIN, JETS, base.GAMMA, base.PBW)},
        "scope": "Exact two-block h4 target preflight on geometric K0/K1/K2. The tested-block kernel is not a global right-Q identity. The complete two-dimensional N3 constrained correction image must be included before selector inference.",
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
