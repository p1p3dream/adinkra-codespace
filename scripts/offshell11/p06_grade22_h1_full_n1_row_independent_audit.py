#!/usr/bin/env python3
"""Independent row-by-row exclusion of every N1 radial correction."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as pbw_api
from p06_curvature_fourform_grade24_selector_weight_preflight import (
    combine, form_source, sign, wedge_l,
)
from p06_grade20_q1_h3_selector_span import unit_source
from p06_selector_n1_left16_grade22_overlap_independent_audit import ftr

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
PRODUCER = P06 / "actual-image-curvature-fourform-grade22-h1-full-n1-row-exclusion.json"
OUT = P06 / "actual-image-curvature-fourform-grade22-h1-full-n1-row-independent-audit.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def radical_act(generator, state):
    bit = generator if generator < 8 else 15 - generator
    annihilator = generator < 8
    if bool(state & (1 << bit)) != annihilator:
        return 0, state
    parity = (state & ((1 << bit) - 1)).bit_count()
    coefficient = -1 if parity % 2 else 1
    if annihilator:
        coefficient *= 2 * (1 if (bit & 5).bit_count() % 2 else -1)
    target = state ^ (1 << bit)
    if target.bit_count() % 2:
        coefficient = -coefficient
    return coefficient, target


def f_entry(pbw, inverse, source_state, target_state):
    states, starts, sizes, offsets, matrix = pbw
    row = inverse[source_state]
    column = inverse[target_state]
    if not starts[row] <= column < starts[row] + sizes[row]:
        return 0
    raw = matrix[offsets[row] + column - starts[row]]
    assert raw % 256 == 0
    return raw // 256 + (660 if row == column else 0)


def full_row(pbw, inverse, input_state, target_state):
    radial = input_state & 255
    hits = []
    count = 0
    for generator in range(16):
        factor, radial_out = radical_act(generator, radial)
        if not factor:
            continue
        for active in range(256):
            count += 1
            source_state = (active << 8) | radial_out
            value = factor * f_entry(pbw, inverse, source_state, target_state)
            if value:
                hits.append([active, generator, value])
    return count, hits


def main():
    expected = json.loads(PRODUCER.read_text())
    pbw = pbw_api.load_pbw()
    inverse = {state: i for i, state in enumerate(pbw[0])}
    rows = []
    for input_state, target_state in ((54817, 26898), (5864, 27070),
                                      (5992, 27543), (5737, 5739)):
        count, hits = full_row(pbw, inverse, input_state, target_state)
        assert count == 2048
        rows.append({"input_state": input_state, "output_state": target_state,
                     "basis_actions": count, "nonzero_hits": hits})
    assert [row["nonzero_hits"] for row in rows] == [[], [], [], [[22, 14, 660]]]

    gamma = np.frombuffer(pbw_api.GAMMA.read_bytes(), dtype="<i2", count=11 * 32 * 32,
                          offset=72).astype(np.int64).reshape(11, 32, 32)
    charge = np.zeros((32, 32), dtype=np.int64)
    for i in range(32):
        charge[i, 31 - i] = sign(i)
    z4 = form_source(gamma, charge, (6, 7, 8, 9), 16)
    z3 = form_source(gamma, charge, (7, 8, 9), 8)
    formal = combine((10, wedge_l(wedge_l(z4, 1), 2)),
                     (3, wedge_l(wedge_l(wedge_l(z3, 1), 2), 3)))
    rotor = np.eye(32, dtype=np.int64) + gamma[0] @ (gamma[1] + gamma[6])
    h2 = combine((1, {mask: value for mask, value in formal.items()
                      if (mask & 65535).bit_count() == 2}), (-154, z4))
    unit = unit_source(h2, rotor)
    target = ftr(unit, 54817, pbw, inverse)
    assert target[26898] == 93265920
    assert target[38433] == -93265920
    assert expected["decisive_target"]["coefficient"] == target[26898]
    report = {
        "schema": "p06-grade22-h1-full-n1-row-independent-audit-v1",
        "passed": False,
        "raw_unit_fock_row_arithmetic_passed": True,
        "valid_selector_inference": False,
        "status": "REJECTED_FRAME_MISMATCH",
        "full_unconstrained_N1_row_basis_dimension": 4096,
        "selected_radial_basis_actions": 2048,
        "rows": rows,
        "reassembled_h2_target": [[26898, target[26898]], [38433, target[38433]]],
        "selector_equation": "Fhat C_h1 = R Fhat B_h2; right-r acts only on the geometric target, not on the correction C.",
        "right_spectator_contract": "A rank-one active operator a y^T acts on fixed active input u by y(u) a; y cannot change the zero reduced-left Fhat row.",
        "producer_sha256": sha(PRODUCER),
        "scope": "The tested 8-bit split-radial basis gives zero Fhat rows when identified directly with unit Fock labels, but that identification is false. Formal r0=(g0-g16)/sqrt2 creates unit vacuum, whereas the 8-bit radial prime annihilates tensor vacuum. Rotor transport is missing; no selector exclusion follows.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(OUT, sha(OUT))


if __name__ == "__main__":
    main()
