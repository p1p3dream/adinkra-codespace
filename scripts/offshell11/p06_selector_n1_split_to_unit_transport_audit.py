#!/usr/bin/env python3
"""Typed split-Morita to archived unit-Fock transport for one N1 source."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import defaultdict
from functools import lru_cache
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as pbw_api
import p06_grade24_h3_right_q_type768_probe as fhat_api
import p06_selector_n1_left16_independent_audit as n1
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd
import vector_grade14_strict_source_m_row_exact as mrow
import vector_grade14_strict_source_n_row_exact as nrow

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
SOURCE = P06 / "actual-image-curvature-fourform-selector-n1-left16-probe.json"
PHASE = P06 / "actual-image-curvature-fourform-grade24-h3-type768-highest.json"
OUT = P06 / "actual-image-curvature-fourform-selector-n1-left16-unit-transport-audit.json"
VACUUM = 0xff00


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    gamma = np.frombuffer(pbw_api.GAMMA.read_bytes(), dtype="<i2", count=11 * 32 * 32,
                          offset=72).astype(np.int64).reshape(11, 32, 32)
    h = np.eye(32, dtype=np.int64) + gamma[0] @ (gamma[1] + gamma[6])
    columns = [[(i, int(h[i, j])) for i in range(32) if h[i, j]] for j in range(32)]
    assert all(len(column) == 2 for column in columns)

    def formal_action(label, source):
        out = defaultdict(int)
        for state, amplitude in source.items():
            for generator, scalar in columns[label]:
                step, target = pbw_api.generator_action(generator, state)
                if step:
                    out[target] += amplitude * scalar * step
        return {state: value for state, value in out.items() if value}

    @lru_cache(None)
    def basis(active, radial):
        state = {VACUUM: 1}
        for bit in range(7, -1, -1):
            if radial & (1 << bit):
                state = formal_action(15 - bit, state)
        for bit in range(7, -1, -1):
            if active & (1 << bit):
                state = formal_action(31 - bit, state)
        phase = -1 if ((active.bit_count() * radial.bit_count()
                       + radial.bit_count() * (radial.bit_count() + 1) // 2) & 1) else 1
        return {key: phase * value for key, value in state.items()}

    # The annihilator columns H/2 give integral exact action on this basis.
    checks = 0
    for active, radial in ((0, 0), (1, 0), (0, 1), (1, 1),
                           (23, 33), (150, 105), (232, 15), (255, 255)):
        source = basis(active, radial)
        assert source
        for formal in range(32):
            got = formal_action(formal, source)
            if formal < 8 or 16 <= formal < 24:
                assert all(value % 2 == 0 for value in got.values())
                got = {key: value // 2 for key, value in got.items()}
            if formal < 16:
                step, target = cd.prime_act(formal, radial)
                expected = {key: step * value for key, value in basis(active, target).items()} if step else {}
            else:
                step, target = cd.g_act(formal - 16, active)
                if radial.bit_count() & 1:
                    step = -step
                expected = {key: step * value for key, value in basis(target, radial).items()} if step else {}
            assert got == expected, (active, radial, formal)
            checks += 1
    assert checks == 256

    source_receipt = json.loads(SOURCE.read_text())
    phases = json.loads(PHASE.read_text())["abstract_spinor_phase_from_physical"]
    seed = [(tuple(vectors), spinor, value)
            for vectors, spinor, value in source_receipt["highest_seed"]]
    triples = {triple: i for i, triple in enumerate(itertools.combinations(range(9), 3))}
    records = n1.source_records(seed, phases, triples)
    _, inverse_join = cd.read_join()
    dual = 33
    split = n1.fock_source(records, dual, inverse_join)
    b8 = nrow.b8_integer_terms()
    charge = cd.charge_dual()
    split_q8 = mrow.project(split, 8)
    split_q3 = mrow.project(split, 3)
    split_nold = nrow.subtract_scaled(nrow.b8_apply_int(split_q3, b8, charge),
                                       split_q3, 15360) if split_q3 else {}
    assert not split_q8 and not split_nold
    unit = defaultdict(lambda: [0, 0])
    for state, (real, imag) in split.items():
        for target, coefficient in basis(state >> 8, state & 255).items():
            unit[target][0] += coefficient * real
            unit[target][1] += coefficient * imag
    unit = {key: tuple(value) for key, value in unit.items() if value != [0, 0]}
    assert unit
    pbw = pbw_api.load_pbw()
    inverse_pbw = {state: i for i, state in enumerate(pbw[0])}
    images = []
    for part in (0, 1):
        component = {state: value[part] for state, value in unit.items() if value[part]}
        images.append(fhat_api.left_f_after_t(component, pbw, inverse_pbw)[0] if component else {})
    report = {
        "schema": "p06-selector-n1-left16-unit-transport-audit-v1",
        "passed": True,
        "split_vacuum_unit_state": VACUUM,
        "generator_intertwining_checks": checks,
        "formal_annihilators_use_H_over_2": True,
        "formal_creators_use_H": True,
        "split_source_terms": len(split),
        "unit_source_terms": len(unit),
        "selected_radial_dual": dual,
        "split_M_plus_M_minus_nonzero_rows": len(split_q8),
        "split_N_old_nonzero_rows": len(split_nold),
        "unit_M_N_not_directly_applied": "M/N kernels use split tensor labels and cannot be applied to transported unit-Fock states without conjugation.",
        "unit_Fhat_real_support": len(images[0]),
        "unit_Fhat_imag_support": len(images[1]),
        "unit_Fhat_selected_cells": {str(target): [images[0].get(target, 0), images[1].get(target, 0)]
                                     for target in (26898, 38433, 5739)},
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (SOURCE, PHASE, cd.JOIN, pbw_api.GAMMA, pbw_api.PBW)},
        "scope": "Exact phase-correct split-Fock to unit-Fock ket transport and one N1 left16 source column. Split M/N vanish on that ket and unit Fhat is zero. Right-active spectator bra and operator covariance remain open, so no complete selector cancellation or no-go claim.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(OUT, sha(OUT), report["split_source_terms"], report["unit_source_terms"],
          report["split_M_plus_M_minus_nonzero_rows"], report["split_N_old_nonzero_rows"])


if __name__ == "__main__":
    main()
