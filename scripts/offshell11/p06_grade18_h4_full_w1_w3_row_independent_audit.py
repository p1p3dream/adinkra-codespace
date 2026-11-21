#!/usr/bin/env python3
"""Full unconstrained W1/W3 row test for the grade18 h4 selector gate."""
from __future__ import annotations

import hashlib
import itertools
import json
from pathlib import Path

import numpy as np

import p06_grade18_geometric_h4_preflight as pre
import p06_grade24_h3_f1_probe as pbw_api
from p06_curvature_fourform_grade24_selector_weight_preflight import form_source, sign
from p06_grade18_h4_full_geometric_obstruction_independent_audit import determinant
from p06_grade22_h1_full_n1_row_independent_audit import radical_act, f_entry
from p06_selector_n1_left16_grade22_overlap_independent_audit import ftr

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
OUT = P06 / "actual-image-curvature-fourform-grade18-h4-full-w1-w3-row-independent-audit.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def wedge_three(a, b, c, radial):
    assert a < b < c
    def pairing(x, y):
        return (-1 if (x & 5).bit_count() % 2 else 1) if x + y == 15 else 0
    terms = [((a, b, c), 1), ((c,), -pairing(a, b)),
             ((b,), pairing(a, c)), ((a,), -pairing(b, c))]
    out = {}
    for factors, scalar in terms:
        if not scalar:
            continue
        state = radial
        for generator in reversed(factors):
            step, state = radical_act(generator, state)
            scalar *= step
            if not scalar:
                break
        if scalar:
            out[state] = out.get(state, 0) + scalar
    return {k: v for k, v in out.items() if v}


def row_hits(pbw, inverse, input_state, output_state):
    radial = input_state & 255
    one = []
    three = []
    one_count = 0
    three_count = 0
    for generator in range(16):
        coefficient, moved = radical_act(generator, radial)
        if not coefficient:
            continue
        for active in range(256):
            one_count += 1
            value = coefficient * f_entry(pbw, inverse, (active << 8) | moved, output_state)
            if value:
                one.append([active, generator, value])
    for triple in itertools.combinations(range(16), 3):
        action = wedge_three(*triple, radial)
        if not action:
            continue
        for active in range(256):
            three_count += 1
            value = sum(coefficient * f_entry(pbw, inverse, (active << 8) | moved, output_state)
                        for moved, coefficient in action.items())
            if value:
                three.append([active, list(triple), value])
    return one_count, one, three_count, three


def main():
    gamma = np.frombuffer(pbw_api.GAMMA.read_bytes(), dtype="<i2", count=11 * 32 * 32,
                          offset=72).astype(np.int64).reshape(11, 32, 32)
    charge = np.zeros((32, 32), dtype=np.int64)
    for i in range(32):
        charge[i, 31 - i] = sign(i)
    z = form_source(gamma, charge, (6, 7, 8, 9), 16)
    assert z == {(1 << 30) | (1 << 31): -16}
    rotor = np.eye(32, dtype=np.int64) + gamma[0] @ (gamma[1] + gamma[6])
    sources = [pre.rotor_transform(pre.lift(z, n), rotor, 64) for n in (4, 2, 0)]
    assert [len(x) for x in sources] == [4004, 364, 4]
    pbw = pbw_api.load_pbw()
    inverse = {state: i for i, state in enumerate(pbw[0])}
    kernel = json.loads(pre.JOIN.read_text())["branches"]["plus"]["integer_kernel_basis"]
    tests = [(54817, 26898), (5864, 27070), (27031, 5739)]
    rows = []
    for input_state, output_state in tests:
        primitive = [ftr(source, input_state, pbw, inverse).get(output_state, 0)
                     for source in sources]
        geometric = [sum(kernel[j][column] * primitive[k]
                         for k, column in enumerate((1, 3, 5))) for j in range(3)]
        n1, hits1, n3, hits3 = row_hits(pbw, inverse, input_state, output_state)
        assert n1 == 2048 and n3 == 28672
        assert not hits1 and not hits3
        rows.append({"input": input_state, "output": output_state,
                     "primitive": primitive, "geometric": geometric,
                     "W1_basis_actions": n1, "W1_hits": hits1,
                     "W3_basis_actions": n3, "W3_hits": hits3})
    expected = [
        [-12148899840, -94206689280, 58279034880],
        [13073448960, 83501383680, -48603709440],
        [-76121210880, -445340712960, 252823633920],
    ]
    assert [row["geometric"] for row in rows] == expected
    det = determinant(expected)
    assert det == 450475082463609744865099776000
    # A nonzero nearby W3 row ensures the test does not annihilate W3 by construction.
    control = row_hits(pbw, inverse, 5737, 5739)
    assert control[1] == [[22, 14, 660]] and len(control[3]) == 7
    assert control[3][0] == [22, [0, 14, 15], 660]
    report = {
        "schema": "p06-grade18-h4-full-w1-w3-row-independent-audit-v1",
        "passed": False,
        "raw_unit_fock_row_arithmetic_passed": True,
        "valid_selector_inference": False,
        "status": "REJECTED_FRAME_MISMATCH",
        "rows": rows,
        "geometric_three_by_three_determinant": det,
        "all_unconstrained_W1_W3_correction_rows_zero": True,
        "W3_nonvacuum_control": {"input": 5737, "output": 5739,
                                  "W1_hit": control[1][0],
                                  "W3_hit_count": len(control[3]), "first_W3_hit": control[3][0]},
        "selector_equation": "Fhat C_h3 = R Fhat B_h4; right-r acts only on geometric B, not on correction C.",
        "source_sha256": {str(path.relative_to(ROOT)): sha(path)
                          for path in (pre.JOIN, pbw_api.PBW, pbw_api.GAMMA)},
        "scope": "The three geometric rows and determinant are valid. W1/W3 zero tests used split-radial generators directly in unit Fock labels without the sealed Spin rotor. Those zero rows do not classify actual correction sources, so no selector no-go follows.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(OUT, sha(OUT))


if __name__ == "__main__":
    main()
