#!/usr/bin/env python3
"""Exact N_old exclusion of the unique grade22 h1 N1 type768 correction."""
from __future__ import annotations

import hashlib
import itertools
import json
from pathlib import Path

import p06_grade24_h3_type768_physical_source as adapter
import p06_grade24_h3_type768_highest_gate as highest
import vector_grade14_odd16_n2_probe as raw
import vector_grade14_strict_source_m_row_exact as mrow
import vector_grade14_strict_source_n_row_exact as nrow
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd


ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
OUT = P06 / "actual-image-curvature-fourform-grade22-h1-type768-nold-rank.json"
PREFLIGHT = P06 / "actual-image-curvature-fourform-grade22-common-parameter-selector-preflight.json"
ADAPTER_AUDIT = P06 / "actual-image-curvature-fourform-grade24-h3-type768-adapter-independent-audit.json"
OLD_REJECTED = P06 / "actual-image-curvature-fourform-grade22-h1-type768-correction.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def add(x: tuple[int, int], y: tuple[int, int]) -> tuple[int, int]:
    return x[0] + y[0], x[1] + y[1]


def main() -> None:
    assert json.loads(PREFLIGHT.read_text())["passed"]
    assert json.loads(OLD_REJECTED.read_text())["valid_correction_inference"] is False
    assert json.loads(ADAPTER_AUDIT.read_text())["vector_gamma_conjugation_entries"] == 9216
    assert json.loads(adapter.HIGHEST.read_text())["abstract_spinor_phase_from_physical"][0] == 1
    _, inverse = cd.read_join()
    triples = {triple: i for i, triple in enumerate(itertools.combinations(range(9), 3))}
    physical: dict[int, tuple[int, int]] = {}
    for factors in itertools.product(*(adapter.vector_numerators(i) for i in (0, 1, 2))):
        axes = tuple(factor[0] for factor in factors)
        assert axes == tuple(sorted(axes))
        z = factors[0][1] * factors[1][1] * factors[2][1]
        index = 44 + triples[axes]
        physical[index] = add(physical.get(index, (0, 0)), (int(z.real), int(z.imag)))
    assert len(physical) == 8
    assert highest.sw(0) == (1, 1, 1, 1)
    # B=v2 wedge v3 wedge v4 is highest84, and e0 highest16, so their
    # product has doubled weight (3,3,3,1), the unique 768 in 84 x 16.
    for root in range(4):
        assert highest.spin_raise(0, root) is None
        for slot, v in enumerate((0, 1, 2)):
            moved = highest.vector_raise(v, root)
            if moved is not None:
                target = [0, 1, 2]
                target[slot] = moved[0]
                assert len(set(target)) < 3

    terms = nrow.b8_integer_terms()
    charge = cd.charge_dual()
    diagnostics = {}
    for dual in (3, 15, 63):
        source: dict[int, tuple[int, int]] = {}
        step, radial = cd.prime_act(0, dual)
        assert step
        for index, coefficient in physical.items():
            for active, factor in inverse[index].items():
                key = (active << 8) | radial
                value = raw.zmul(coefficient, factor)
                source[key] = add(source.get(key, (0, 0)),
                                  (step * value[0], step * value[1]))
        source = {key: value for key, value in source.items() if value != (0, 0)}
        assert source
        q8 = mrow.project(source, 8)
        q3 = mrow.project(source, 3)
        b8 = nrow.b8_apply_int(q3, terms, charge) if q3 else {}
        residual = nrow.subtract_scaled(b8, q3, 15360)
        diagnostics[str(dual)] = {
            "source_support": len(source), "source_first": [*min(source.items())[0:1], *source[min(source)]],
            "q8_support": len(q8), "q3_support": len(q3),
            "N_old_support": len(residual),
            "N_old_first": [min(residual), *residual[min(residual)]] if residual else None,
        }
    assert diagnostics["3"]["N_old_support"] == 0
    assert diagnostics["15"]["q8_support"] == 0
    assert diagnostics["15"]["q3_support"] == 16
    assert diagnostics["15"]["N_old_support"] == 32
    assert diagnostics["15"]["source_first"] == [49166, -128, 0]
    assert diagnostics["15"]["N_old_first"] == [1736, 83577658398474240000, 0]
    assert diagnostics["63"]["N_old_support"] == 177
    receipt = {
        "schema": "p06-grade22-h1-type768-nold-rank-v1",
        "passed": True,
        "highest_weight_doubled": [3, 3, 3, 1],
        "N1_type768_source_multiplicity": 1,
        "physical84_terms": [[k, *v] for k, v in sorted(physical.items())],
        "dual_column_diagnostics": diagnostics,
        "rank_argument": "The unique Spin9 type768 in physical84 tensor radical16 has one source copy at N1. N_old is Spin9-equivariant and acts in the left Morita factor. The nonzero exact residual at dual column15 proves its restriction to that irreducible source is injective. Thus C_plus and C_minus have no N1 type768 correction at h1. Physical44 tensor radical16 has dimension704 and cannot contain type768.",
        "selector_scope": "Combined with the separate nonzero h2 right-Q target, this excludes the grade22 constrained line on the tested physical-null 84 highest input, subject to independent source/row replay. No other grade or mixed architecture is excluded.",
        "superseded_diagnostic": str(OLD_REJECTED.relative_to(ROOT)),
        "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in
                         (PREFLIGHT, OLD_REJECTED, ADAPTER_AUDIT, adapter.HIGHEST,
                          adapter.PHYS, adapter.JOIN, cd.WEYL / "receipt.json")},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
