#!/usr/bin/env python3
"""Independent native-source and unit-Fock audit of the N1 left-768 line."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import defaultdict
from pathlib import Path

import p06_grade24_h3_f1_probe as unit_api
import p06_grade24_h3_right_q_type768_probe as fhat_api
import p06_grade24_h3_type768_physical_source as physical_api
import p06_selector_split_to_unit_fock_adapter as bridge
import vector_grade14_strict_source_b8_probe as b8_api
import vector_grade14_strict_source_m_row_exact as m_api
import vector_grade14_strict_source_n_row_exact as n_api
import vector_grade14_transverse_scalar_coordinate_charge_dual as split

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
PRODUCER = P06 / "actual-image-curvature-fourform-grade22-h1-type768-nold-rank.json"
BRIDGE = P06 / "actual-image-selector-split-to-unit-fock-adapter.json"
OUT = P06 / "actual-image-curvature-fourform-selector-n1-left768-independent-audit.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def add(a: tuple[int, int], b: tuple[int, int]) -> tuple[int, int]:
    return a[0] + b[0], a[1] + b[1]


def physical_highest() -> dict[int, tuple[int, int]]:
    triples = {triple: i for i, triple in enumerate(itertools.combinations(range(9), 3))}
    out: dict[int, tuple[int, int]] = {}
    for factors in itertools.product(*(physical_api.vector_numerators(i) for i in (0, 1, 2))):
        axes = tuple(v for v, _ in factors)
        assert axes == tuple(sorted(axes))
        value = factors[0][1] * factors[1][1] * factors[2][1]
        coefficient = (int(value.real), int(value.imag))
        index = 44 + triples[axes]
        out[index] = add(out.get(index, (0, 0)), coefficient)
    return {index: value for index, value in out.items() if value != (0, 0)}


def split_source(physical, inverse, dual):
    step, radial = split.prime_act(0, dual)
    out = defaultdict(lambda: (0, 0))
    if not step:
        return {}
    for index, coefficient in physical.items():
        for active, factor in inverse[index].items():
            real = coefficient[0] * factor[0] - coefficient[1] * factor[1]
            imag = coefficient[0] * factor[1] + coefficient[1] * factor[0]
            key = (active << 8) | radial
            out[key] = add(out[key], (step * real, step * imag))
    return {key: value for key, value in out.items() if value != (0, 0)}


def n_old(q3, terms, charge):
    """Direct B8 word accumulation, independent of n_api.b8_apply_int."""
    b8 = defaultdict(lambda: (0, 0))
    for mask, coefficient in terms:
        for state, value in q3.items():
            target, action = b8_api.act_word(mask, state, charge)
            if action:
                b8[target] = add(b8[target], (coefficient * action * value[0],
                                               coefficient * action * value[1]))
    residual = {}
    for key in set(b8) | set(q3):
        a = b8.get(key, (0, 0))
        b = q3.get(key, (0, 0))
        value = (a[0] - 15360 * b[0], a[1] - 15360 * b[1])
        if value != (0, 0):
            residual[key] = value
    return residual


def unit_fhat(source, h, pbw, inverse_pbw):
    unit = defaultdict(lambda: (0, 0))
    for state, value in source.items():
        for target, factor in bridge.basis(state >> 8, state & 255, h).items():
            unit[target] = add(unit[target], (factor * value[0], factor * value[1]))
    unit = {key: value for key, value in unit.items() if value != (0, 0)}
    images = []
    for part in (0, 1):
        column = {key: value[part] for key, value in unit.items() if value[part]}
        images.append(fhat_api.left_f_after_t(column, pbw, inverse_pbw)[0] if column else {})
    return unit, images


def main() -> None:
    producer = json.loads(PRODUCER.read_text())
    assert producer["passed"]
    assert json.loads(BRIDGE.read_text())["passed"]
    physical = physical_highest()
    assert [[k, *v] for k, v in sorted(physical.items())] == producer["physical84_terms"]
    _, inverse = split.read_join()
    terms = n_api.b8_integer_terms()
    charge = split.charge_dual()
    h = bridge.load_h()
    pbw = unit_api.load_pbw()
    inverse_pbw = {state: i for i, state in enumerate(pbw[0])}
    rows = []
    for dual in (3, 15, 31, 63):
        source = split_source(physical, inverse, dual)
        assert len(source) == 1
        q8 = m_api.project(source, 8)
        q3 = m_api.project(source, 3)
        residual = n_old(q3, terms, charge)
        unit, images = unit_fhat(source, h, pbw, inverse_pbw)
        row = {
            "split_dual": dual,
            "split_source": [[key, *value] for key, value in sorted(source.items())],
            "native_M_q8_support": len(q8),
            "native_q3_support": len(q3),
            "native_N_old_support": len(residual),
            "native_N_old_first": [min(residual), *residual[min(residual)]] if residual else None,
            "unit_source_support": len(unit),
            "unit_Fhat_real_support": len(images[0]),
            "unit_Fhat_imag_support": len(images[1]),
            "unit_Fhat_first_real": [min(images[0]), images[0][min(images[0])]] if images[0] else None,
        }
        if str(dual) in producer["dual_column_diagnostics"]:
            prior = producer["dual_column_diagnostics"][str(dual)]
            assert row["native_M_q8_support"] == prior["q8_support"]
            assert row["native_q3_support"] == prior["q3_support"]
            assert row["native_N_old_support"] == prior["N_old_support"]
            assert row["native_N_old_first"] == prior["N_old_first"]
        rows.append(row)
    assert rows[1]["split_source"] == [[49166, -128, 0]]
    assert rows[1]["native_N_old_first"] == [1736, 83577658398474240000, 0]
    # A mutation of the source coefficient must change the exact N_old row.
    mutated = {49166: (-127, 0)}
    changed = n_old(m_api.project(mutated, 3), terms, charge)
    assert changed[1736] != tuple(rows[1]["native_N_old_first"][1:])
    receipt = {
        "schema": "p06-selector-n1-left768-independent-audit-v1",
        "passed": True,
        "source_type": "physical84 tensor radical16 highest (3,3,3,1); one reduced-left768 copy",
        "rows": rows,
        "mutation_detected": True,
        "frame_contract": "M_sigma and N_old use native split tensor kets. Fhat uses phase-correct U_cd split-to-unit kets. The right-active Morita spectator is not fixed by this source test.",
        "inference": "The physical84 N1 left768 highest has nonzero native N_old, so this individual irreducible source copy is not contained in either C_sigma. This does not exclude other left768 copies or arbitrary combinations across physical44,84,128 sectors.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (PRODUCER, BRIDGE, split.JOIN, unit_api.PBW,
                                      cd_path())},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(OUT, sha(OUT))


def cd_path() -> Path:
    return split.WEYL / "receipt.json"


if __name__ == "__main__":
    main()
