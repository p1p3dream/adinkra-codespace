#!/usr/bin/env python3
"""Exact type768 N1 constrained-source correction canary at grade22 h2."""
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
OUT = P06 / "actual-image-curvature-fourform-grade22-h1-type768-correction.json"
PREFLIGHT = P06 / "actual-image-curvature-fourform-grade22-common-parameter-selector-preflight.json"
ADAPTER_AUDIT = P06 / "actual-image-curvature-fourform-grade24-h3-type768-adapter-independent-audit.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    assert json.loads(PREFLIGHT.read_text())["passed"]
    assert json.loads(ADAPTER_AUDIT.read_text())["vector_gamma_conjugation_entries"] == 9216
    assert json.loads(adapter.HIGHEST.read_text())["abstract_spinor_phase_from_physical"][0] == 1
    _, inverse = cd.read_join()
    triples = {triple: index for index, triple in enumerate(itertools.combinations(range(9), 3))}
    # Spin9 B=v2 wedge v3 wedge v4 is highest 84. Each positive complex
    # vector is mapped to two real H-frame coordinates by the audited adapter.
    source: dict[int, tuple[int, int]] = {}
    physical_terms = []
    for factors in itertools.product(*(adapter.vector_numerators(i) for i in (0, 1, 2))):
        axes = tuple(term[0] for term in factors)
        assert axes == tuple(sorted(axes))
        coefficient = factors[0][1] * factors[1][1] * factors[2][1]
        physical = 44 + triples[axes]
        gaussian = (int(coefficient.real), int(coefficient.imag))
        physical_terms.append([physical, *gaussian])
        for active, factor in inverse[physical].items():
            key = (active << 8) | 1  # formal radical highest r0, phase +1
            value = raw.zmul(gaussian, factor)
            old = source.get(key, (0, 0))
            source[key] = old[0] + value[0], old[1] + value[1]
    source = {key: value for key, value in source.items() if value != (0, 0)}
    assert len(physical_terms) == 8
    assert source == {49153: (-64, 0)}
    # Highest weight is doubled (2,2,2,0)+(1,1,1,1)=(3,3,3,1),
    # the unique 768 in physical84 tensor radical16.
    assert highest.sw(0) == (1, 1, 1, 1)
    for root in range(4):
        assert highest.spin_raise(0, root) is None
        raised = {}
        for slot, v in enumerate((0, 1, 2)):
            moved = highest.vector_raise(v, root)
            if moved is None:
                continue
            target = [0, 1, 2]
            target[slot] = moved[0]
            if len(set(target)) == 3:
                raised[tuple(sorted(target))] = raised.get(tuple(sorted(target)), 0) + moved[1]
        assert not any(raised.values())
    extreme = mrow.project(source, 8)
    assert not extreme
    q3 = mrow.project(source, 3)
    assert len(q3) == 4
    b8 = nrow.b8_apply_int(q3, nrow.b8_integer_terms(), cd.charge_dual())
    nold = nrow.subtract_scaled(b8, q3, 15360)
    assert not nold
    receipt = {
        "schema": "p06-grade22-h1-type768-constrained-correction-v1",
        "passed": False,
        "valid_correction_inference": False,
        "highest_weight_doubled": [3, 3, 3, 1],
        "physical84_times_radical16_768_multiplicity": 1,
        "physical_terms": physical_terms,
        "canonical_Fock_source": [[key, *value] for key, value in sorted(source.items())],
        "q8_support": len(extreme),
        "q3_support": len(q3),
        "N_old_residual_support": len(nold),
        "C_plus_C_minus_membership": "Not established. This one-column diagnostic has Fock charge -1; q8 and N_old vanish trivially and Fhat also vanishes. The full typed Morita N1 correction must be tested across dual columns reaching the relevant q=+/-6 source.",
        "selector_status": "No selector inference. The h2 target must be reduced modulo the complete constrained type768 N1 correction image.",
        "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in
                         (PREFLIGHT, ADAPTER_AUDIT, adapter.HIGHEST, adapter.PHYS,
                          adapter.JOIN, cd.WEYL / "receipt.json")},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
