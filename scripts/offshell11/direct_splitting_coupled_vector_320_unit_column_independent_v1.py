#!/usr/bin/env python3
"""Independent Weyl-word and full-filter replay of the joined unit column."""

from __future__ import annotations

import hashlib
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

import direct_splitting_fourform330_scalar_gate as scalar
import p06_grade24_h3_f1_probe as fock
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

ROOT = Path(__file__).resolve().parents[2]
PRIMARY = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_unit_column_join_v1.json"
OUT = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_unit_column_independent_v1.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def gamma_frame():
    g, c, _ = scalar.frame()
    frame = [g[0]]
    for axis in range(1, 6):
        frame.extend((g[axis] + g[axis + 5], g[axis] - g[axis + 5]))
    return frame, c


def b_form(frame, c, ext):
    product = c.copy()
    for axis in ext:
        product = product @ frame[axis]
    assert np.array_equal(product.T, -product)
    return product


def direct_weyl(b, state, transport):
    output: dict[int, int] = defaultdict(int)
    for a in range(32):
        for beta in range(a + 1, 32):
            coefficient = int(b[a, beta])
            if not coefficient:
                continue
            x, sx = transport[a]
            y, sy = transport[beta]
            orientation = sx * sy * (1 if x < y else -1)
            step, target = fock.direct_term_action((1 << x) | (1 << y), state)
            if step:
                output[target] += coefficient * orientation * step
    return {state: value for state, value in output.items() if value}


def target_image(source, pbw):
    states, starts, sizes, offsets, matrix = pbw
    inverse = {state: index for index, state in enumerate(states)}
    result: dict[int, int] = defaultdict(int)
    inspected = 0
    for state, coefficient in source.items():
        index = inverse[state]
        first, size = starts[index], sizes[index]
        for row in range(first, first + size):
            output = states[row]
            if abs(fock.charge(output)) != 6:
                continue
            raw = matrix[offsets[row] + index - first]
            assert raw % 256 == 0
            value = raw // 256 + (660 if row == index else 0)
            result[output] += coefficient * 87178291200 * value
            inspected += 1
    return {state: value for state, value in result.items() if value}, inspected


def main() -> None:
    assert not OUT.exists()
    primary = json.loads(PRIMARY.read_text())
    assert primary["passed"] and primary["input_unit_fock_state"] == 38632
    frame, c = gamma_frame()
    b = b_form(frame, c, (1, 3, 5, 7))
    transport = cd.charge_dual()
    states = (0, 1, 10390, 38632, 65535)
    weyl = {state: direct_weyl(b, state, transport) for state in states}
    assert [[state, value] for state, value in sorted(weyl[38632].items())] == primary["L330_output"]
    target, inspected = target_image(weyl[38632], fock.load_pbw())
    assert [[state, value] for state, value in sorted(target.items())] == primary["full_Fhat_output"]
    changed = b.copy()
    changed[0, 31] += 1
    assert not np.array_equal(changed, b)
    # This mutation is checked at the operator level even if it misses the chosen ket.
    assert not np.array_equal(changed.T, -changed)
    report = {
        "schema": "coupled-vector-320-unit-column-independent-v1",
        "passed": True,
        "method": "Direct two-generator Weyl words, independent of ordered D-action and divergence replay",
        "literal_source_states": list(states),
        "weyl_output_support_by_state": {str(state): len(column)
                                         for state, column in weyl.items()},
        "target_pbw_cells_inspected": inspected,
        "L330_column_matches_primary": True,
        "full_Fhat_column_matches_primary": True,
        "wrong_B_symmetry_mutation_detected": True,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (PRIMARY, cd.GAMMA, fock.PBW,
                                      Path(scalar.__file__), Path(cd.__file__),
                                      Path(fock.__file__), Path(__file__))},
        "boundary": "Independent one-column unit-momentum replay only. Does not establish a coupled-kernel source, full polynomial map, near-null image lattice, or irreducibility.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "target_keys": len(target), "pbw_cells": inspected}))


if __name__ == "__main__":
    main()
