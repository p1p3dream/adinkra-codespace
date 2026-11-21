#!/usr/bin/env python3
"""Exact omitted N1 reduced-left type16 correction and bounded Fhat probe."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import defaultdict
from pathlib import Path

import p06_grade18_h3_84_typed_nold as a84
import p06_grade18_h3_type768_highest as h3
import p06_grade24_h3_type768_highest_gate as abstract
import p06_grade24_h3_type768_physical_source as adapter
import p06_grade24_h3_f1_probe as base
import p06_grade24_h3_right_q_type768_probe as gate
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd
import vector_grade14_strict_source_m_row_exact as mrow
import vector_grade14_strict_source_n_row_exact as nrow
from p06_grade22_common_parameter_selector_preflight import right_ftr
from p06_grade20_q1_h3_selector_span import unit_source
from p06_curvature_fourform_grade24_selector_weight_preflight import form_source, sign, wedge_l, combine

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
OUT = BASE / "actual-image-curvature-fourform-selector-n1-left16-probe.json"
SPINOR = BASE / "actual-image-curvature-fourform-grade24-h3-type768-highest.json"
TARGET = (1, 1, 1, 1)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def raise_one(key: tuple[tuple[int, int, int], int], root: int) -> dict:
    vectors, spinor = key
    out = defaultdict(int)
    for slot, index in enumerate(vectors):
        moved = h3.vector_raise(index, root)
        if moved is None:
            continue
        changed = list(vectors)
        changed[slot] = moved[0]
        if len(set(changed)) == 3:
            out[(tuple(sorted(changed)), spinor)] += moved[1] * h3.inversion_sign(changed)
    moved = h3.spin_raise(spinor, root)
    if moved is not None:
        out[(vectors, moved)] += 1
    return {key: value for key, value in out.items() if value}


def gaussian(value: complex) -> tuple[int, int]:
    assert value.real == int(value.real) and value.imag == int(value.imag)
    return int(value.real), int(value.imag)


def main() -> None:
    columns = []
    for vectors in itertools.combinations(range(9), 3):
        for spinor in range(16):
            weight = tuple(sum(h3.vw(v)[i] for v in vectors) + h3.sw(spinor)[i]
                           for i in range(4))
            if weight == TARGET:
                columns.append((vectors, spinor))
    assert len(columns) == 26
    images = [[raise_one(key, root) for key in columns] for root in range(4)]
    rows = []
    for block in images:
        keys = sorted(set().union(*(set(col) for col in block)))
        rows.extend([[col.get(key, 0) for col in block] for key in keys])
    rank, nullspace = h3.rref_nullspace(rows, len(columns))
    assert rank == 25 and len(nullspace) == 1
    seed = [(columns[i][0], columns[i][1], value)
            for i, value in enumerate(nullspace[0]) if value]
    assert seed and all(sum(coef * raise_one((vectors, spinor), root).get(key, 0)
                            for vectors, spinor, coef in seed) == 0
                        for root in range(4)
                        for key in set().union(*(set(raise_one((v, s), root))
                                                 for v, s, _ in seed)))

    phases = json.loads(SPINOR.read_text())["abstract_spinor_phase_from_physical"]
    triples = {triple: index for index, triple in
               enumerate(itertools.combinations(range(9), 3))}
    records = defaultdict(complex)
    for vectors, spinor, coefficient in seed:
        for choices in itertools.product(*(adapter.vector_numerators(v) for v in vectors)):
            axes = [entry[0] for entry in choices]
            if len(set(axes)) != 3:
                continue
            factor = coefficient * phases[spinor] * h3.inversion_sign(axes)
            for _, value in choices:
                factor *= value
            records[(44 + triples[tuple(sorted(axes))], spinor)] += factor
    records = {key: value for key, value in records.items() if value}
    assert records
    _, inverse_join = cd.read_join()
    pbw = base.load_pbw()
    inverse_index = {state: index for index, state in enumerate(pbw[0])}

    def fock(dual: int) -> dict[int, tuple[int, int]]:
        result = {}
        for (physical, spinor), coefficient in records.items():
            step, radial = cd.prime_act(spinor, dual)
            if not step:
                continue
            for active, value in inverse_join[physical].items():
                key = (active << 8) | radial
                z = cd.zmul(gaussian(coefficient), value)
                old = result.get(key, (0, 0))
                result[key] = (old[0] + step * z[0], old[1] + step * z[1])
        return {key: value for key, value in result.items() if value != (0, 0)}

    selected = {}
    nonzero_duals = []
    b8_terms = nrow.b8_integer_terms()
    charge_dual = cd.charge_dual()
    max_q3 = 0
    for dual in range(256):
        source = fock(dual)
        q8 = mrow.project(source, 8) if source else {}
        q3 = mrow.project(source, 3) if source else {}
        b8 = nrow.b8_apply_int(q3, b8_terms, charge_dual) if q3 else {}
        nold = nrow.subtract_scaled(b8, q3, 15360)
        assert not q8 and not nold
        max_q3 = max(max_q3, len(q3))
        images = []
        for part in (0, 1):
            component = {state: value[part] for state, value in source.items() if value[part]}
            images.append(gate.left_f_after_t(component, pbw, inverse_index)[0])
        if images[0] or images[1]:
            nonzero_duals.append(dual)
        if dual in (15, 33, 105, 232):
            selected[str(dual)] = {"source_support": len(source),
                                   "Fhat_real": sorted(images[0].items()),
                                   "Fhat_imag": sorted(images[1].items())}

    receipt = {
        "schema": "p06-fourform-selector-n1-left16-probe-v1",
        "passed": False,
        "raw_abstract_and_split_arithmetic_passed": True,
        "valid_C_sigma_inference": False,
        "source_factor": "reduced left physical84 tensor Lambda1(radical spinor16); right-active dual spectator not yet coupled",
        "target_doubled_highest": TARGET,
        "weight_columns": len(columns),
        "raising_rank": rank,
        "highest_seed": [[list(vectors), spinor, coefficient]
                         for vectors, spinor, coefficient in seed],
        "typed_source_record_count": len(records),
        "all_radial_dual_columns_checked": 256,
        "M_plus_M_minus_and_N_old_all_columns_zero": True,
        "max_q3_support": max_q3,
        "Fhat_nonzero_radial_duals_unrotated_diagnostic": nonzero_duals,
        "selected_radial_Fhat_images_unrotated_diagnostic": selected,
        "valid_unit_fock_image_inference": False,
        "basis_gap": "The split (active<<8)|radial tensor states were fed directly to OMEGAPB1 without the sealed null Spin rotor; M, N, and Fhat values are raw diagnostics only.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (SPINOR, adapter.PHYS, cd.JOIN, base.PBW)},
        "scope": "Exact abstract left16 highest and typed split-frame records only. Unrotated M, N, and Fhat columns are invalid as unit-Fock certificates pending the tensor-to-unit Spin adapter. Right-spectator coupling remains open.",
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
