#!/usr/bin/env python3
"""All-256-dual exact C_sigma kernel of four N3 type768 corrections."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import p06_grade18_h3_84_typed_nold as a84
import p06_grade24_h3_type768_highest_gate as abstract
import vector_grade14_strict_source_m_row_exact as mrow
import vector_grade14_strict_source_n_row_exact as nrow
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
HIGHEST = BASE / "actual-image-curvature-fourform-grade18-h3-type768-highest.json"
SOURCE44 = BASE / "actual-image-curvature-fourform-grade18-h3-type768-44-physical-source.json"
SCREEN84 = BASE / "actual-image-curvature-fourform-grade18-h3-84-typed-nold.json"
OUT = BASE / "actual-image-curvature-fourform-grade18-h3-n3-full-correction-kernel.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def add_scaled(a: dict, b: dict, scale: int) -> dict:
    result = dict(a)
    for key, value in b.items():
        result[key] = result.get(key, 0) + scale * value
    return {key: value for key, value in result.items() if value}


def main() -> None:
    highest = json.loads(HIGHEST.read_text())
    typed44 = json.loads(SOURCE44.read_text())
    screen84 = json.loads(SCREEN84.read_text())
    assert highest["passed"] and typed44["passed"] and screen84["passed"]
    phases = json.loads(abstract.OUT.read_text())["abstract_spinor_phase_from_physical"]
    sources84 = [a84.records(seed, phases) for seed in highest["envelopes"]["84"]["highest_vectors"]]
    assert len(sources84) == 3
    surviving84 = add_scaled({key: -13 * value for key, value in sources84[1].items()}, sources84[2], 9)
    source44 = {(physical, a, b, c): complex(re, im)
                for physical, a, b, c, re, im in typed44["source_records"]}
    assert len(surviving84) and len(source44) == typed44["source_record_count"]
    _, inverse = cd.read_join()
    terms = nrow.b8_integer_terms()
    charge = cd.charge_dual()
    source_records = (surviving84, source44)
    diagnostics = []
    first_nonzero = [None, None]
    max_fock = [0, 0]
    max_q3 = [0, 0]
    for dual in range(256):
        row = {"dual": dual, "sources": []}
        for index, records in enumerate(source_records):
            fock = a84.fock_source(records, dual, inverse)
            q8 = mrow.project(fock, 8) if fock else {}
            q3 = mrow.project(fock, 3) if fock else {}
            b8 = nrow.b8_apply_int(q3, terms, charge) if q3 else {}
            nold = nrow.subtract_scaled(b8, q3, 15360)
            max_fock[index] = max(max_fock[index], len(fock))
            max_q3[index] = max(max_q3[index], len(q3))
            if (q8 or nold) and first_nonzero[index] is None:
                first_nonzero[index] = {"dual": dual,
                                        "M_q8_first": [min(q8), *q8[min(q8)]] if q8 else None,
                                        "N_old_first": [min(nold), *nold[min(nold)]] if nold else None}
            row["sources"].append({"fock_support": len(fock), "q8_support": len(q8),
                                   "q3_support": len(q3), "nold_support": len(nold)})
        if any(item["q3_support"] or item["q8_support"] for item in row["sources"]):
            diagnostics.append(row)
        if dual % 32 == 0:
            print(f"dual {dual}/256", flush=True)
    assert first_nonzero == [None, None]
    assert screen84["nold_rank_lower_bound"] == 2
    # The 84-part kernel vector [0,-13,9] is now checked on all 256
    # dual Fock columns. The 44 copy is independently zero everywhere.
    # The two exact residual witness rows in SCREEN84 show rank >=2;
    # these two all-column null vectors show rank <=2.
    receipt = {
        "schema": "p06-grade18-h3-n3-full-correction-kernel-v1", "passed": True,
        "source_basis_order": ["84_seed0", "84_seed1", "84_seed2", "44_seed0"],
        "exact_C_sigma_kernel_basis": [[0, -13, 9, 0], [0, 0, 0, 1]],
        "M_plus_M_minus_and_N_old_rank": 2,
        "all_dual_fock_columns_checked": 256,
        "active_dual_diagnostics": diagnostics,
        "source_record_supports": [len(surviving84), len(source44)],
        "max_fock_support": max_fock, "max_q3_support": max_q3,
        "lower_rank_witnesses": screen84["nold_rank_witnesses"],
        "input_sha256": {str(p.relative_to(ROOT)): sha(p)
                         for p in (HIGHEST, SOURCE44, SCREEN84, abstract.OUT, cd.JOIN,
                                   cd.WEYL / "receipt.json")},
        "scope": "Complete four-copy Spin9 type768 N3 correction source kernel in the typed 84+44 physical envelope. It does not show either surviving source lies in the Fhat preimage of the geometric h4 right-Q target.",
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
