#!/usr/bin/env python3
"""Independent exact selected-column overlap audit for the N1 left16 source."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as pbw_api
import p06_grade24_h3_type768_physical_source as physical_api
import p06_selector_n1_left16_independent_audit as n1
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd
from p06_curvature_fourform_grade24_selector_weight_preflight import (
    combine, form_source, sign, wedge_l,
)
from p06_grade20_q1_h3_selector_span import unit_source

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
PRODUCER = P06 / "actual-image-curvature-fourform-selector-n1-left16-grade22-overlap.json"
N1 = P06 / "actual-image-curvature-fourform-selector-n1-left16-probe.json"
PHASE = P06 / "actual-image-curvature-fourform-grade24-h3-type768-highest.json"
OUT = P06 / "actual-image-curvature-fourform-selector-n1-left16-grade22-overlap-independent-audit.json"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def ftr(source, state, pbw, inverse):
    prepared = pbw_api.terms(sorted(source.items()))
    right = defaultdict(int)
    for generator, factor in ((0, 1), (16, -1)):
        scalar, moved = pbw_api.generator_action(generator, state)
        if scalar:
            right[moved] += factor * scalar
    after = defaultdict(int)
    for moved, factor in right.items():
        for target, scalar in pbw_api.source_action(moved, prepared).items():
            after[target] += factor * scalar
    states, starts, sizes, offsets, matrix = pbw
    output = defaultdict(int)
    for moved, coefficient in after.items():
        if not coefficient:
            continue
        row = inverse[moved]
        for j in range(sizes[row]):
            column = starts[row] + j
            target = states[column]
            if abs(pbw_api.charge(target)) != 6:
                continue
            raw = matrix[offsets[row] + j]
            assert raw % 256 == 0
            factor = raw // 256 + (660 if row == column else 0)
            output[target] += coefficient * factor
    return {key: value for key, value in output.items() if value}


def main():
    expected = json.loads(PRODUCER.read_text())
    probe = json.loads(N1.read_text())
    _, inverse_join = cd.read_join()
    triples = {x: i for i, x in enumerate(itertools.combinations(range(9), 3))}
    physical = defaultdict(int)
    for choice in itertools.product(*(physical_api.vector_numerators(i) for i in (1, 2, 3))):
        axes = [x[0] for x in choice]
        parity = sum(axes[i] > axes[j] for i in range(3) for j in range(i + 1, 3))
        factor = (-1 if parity % 2 else 1)
        for _, value in choice:
            factor *= value
        physical[44 + triples[tuple(sorted(axes))]] += factor
    active = defaultdict(complex)
    for row, factor in physical.items():
        for index, (re, im) in inverse_join[row].items():
            active[index] += factor * complex(re, im)
    assert {k: v for k, v in active.items() if v} == {232: 32}
    # C_F[u,v] = (-1)^popcount(u&0xaa) delta_(v,u xor 255).
    y = {u: (-1 if (u & 0xaa).bit_count() & 1 else 1) * active.get(u ^ 255, 0)
         for u in range(256)}
    assert {k: v for k, v in y.items() if v} == {23: -32}

    gamma = np.frombuffer(pbw_api.GAMMA.read_bytes(), dtype="<i2", count=11 * 32 * 32,
                          offset=72).astype(np.int64).reshape(11, 32, 32)
    charge = np.zeros((32, 32), dtype=np.int64)
    for i in range(32):
        charge[i, 31 - i] = sign(i)
    z4 = form_source(gamma, charge, (6, 7, 8, 9), 16)
    z3 = form_source(gamma, charge, (7, 8, 9), 8)
    l2z4 = wedge_l(wedge_l(z4, 1), 2)
    l3z3 = wedge_l(wedge_l(wedge_l(z3, 1), 2), 3)
    formal = combine((10, l2z4), (3, l3z3))
    rotor = np.eye(32, dtype=np.int64) + gamma[0] @ (gamma[1] + gamma[6])
    unit = unit_source(formal, rotor)
    pbw = pbw_api.load_pbw()
    inverse = {state: i for i, state in enumerate(pbw[0])}
    nonzero = {}
    for radial in range(256):
        image = ftr(unit, (23 << 8) | radial, pbw, inverse)
        if image:
            nonzero[radial] = sorted(image.items())
    assert nonzero == {104: [(27543, -54912000), (38763, 54912000)]}

    phases = json.loads(PHASE.read_text())["abstract_spinor_phase_from_physical"]
    seed = [(tuple(vectors), spinor, factor) for vectors, spinor, factor in probe["highest_seed"]]
    records = n1.source_records(seed, phases, triples)
    correction = n1.fock_source(records, 104, inverse_join)
    correction_image = {}
    for part in (0, 1):
        component = {state: value[part] for state, value in correction.items() if value[part]}
        if component:
            image = n1.fhat_api.left_f_after_t(component, pbw, inverse)[0]
            correction_image.update(image)
    assert not correction_image
    assert expected["grade22_h2_target_nonzero_radial_columns"] == {
        "104": [[27543, -54912000], [38763, 54912000]]}
    report = {
        "schema": "p06-selector-n1-left16-grade22-overlap-independent-audit-v1",
        "passed": False,
        "raw_split_to_unit_arithmetic_passed": True,
        "valid_selector_inference": False,
        "status": "REJECTED_FRAME_MISMATCH",
        "physical_B_active": [[232, 32]],
        "right_covector": [[23, -32]],
        "h2_target_radial_support": [104],
        "h2_target_column104": [[27543, -54912000], [38763, 54912000]],
        "omitted_left16_Fhat_column104_zero": True,
        "right_action_order": "right r, unit source T, archived left F",
        "producer_sha256": digest(PRODUCER),
        "scope": "The split-Morita source was identified directly with unit Fock labels before Fhat. Formal radical generators require the sealed Spin rotor, so the apparent radial104 nonoverlap is not a selector exclusion.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(OUT, digest(OUT))


if __name__ == "__main__":
    main()
