#!/usr/bin/env python3
"""Exact native split M/N screen of all eight typed physical128 N1 sources."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import p06_selector_n1_left16_independent_audit as source_api
import vector_grade14_transverse_scalar_coordinate_charge_dual as split
import vector_grade14_strict_source_m_row_exact as mrow
import vector_grade14_strict_source_n_row_exact as nrow

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
SOURCE = BASE / "actual-image-selector-n1-128-physical-source.json"
CHARACTER = BASE / "actual-image-selector-n1-complete-left-character.json"
OUT = BASE / "actual-image-selector-n1-128-source-membership.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    typed = json.loads(SOURCE.read_text())
    assert typed["passed"] and len(typed["sources"]) == 8
    assert json.loads(CHARACTER.read_text())["passed"]
    _, inverse_join = split.read_join()
    terms = nrow.b8_integer_terms()
    charge = split.charge_dual()
    entries = []
    for item in typed["sources"]:
        records = {(128 + physical, radical): complex(real, imaginary)
                   for physical, radical, real, imaginary in item["physical_free_records"]}
        assert len(records) == item["physical_free_support"]
        witness = None
        maximum_source = maximum_q3 = 0
        checked = 0
        for dual in range(256):
            source = source_api.fock_source(records, dual, inverse_join)
            q8 = mrow.project(source, 8)
            q3 = mrow.project(source, 3)
            nold = nrow.subtract_scaled(nrow.b8_apply_int(q3, terms, charge), q3, 15360) if q3 else {}
            checked += 1
            maximum_source = max(maximum_source, len(source))
            maximum_q3 = max(maximum_q3, len(q3))
            if q8 or nold:
                witness = {"dual": dual,
                           "M_q8_support": len(q8), "N_old_support": len(nold),
                           "first_M": [min(q8), *q8[min(q8)]] if q8 else None,
                           "first_N_old": [min(nold), *nold[min(nold)]] if nold else None}
                break
        entries.append({"doubled_highest": item["doubled_highest"],
                        "physical_free_support": len(records),
                        "dual_columns_checked": checked,
                        "maximum_source_support": maximum_source,
                        "maximum_q3_support": maximum_q3,
                        "first_constraint_witness": witness,
                        "all_256_split_constraints_zero": checked == 256 and witness is None})
        print(item["doubled_highest"], "checked", checked, "witness", witness,
              flush=True)
    receipt = {
        "schema": "p06-selector-n1-128-source-membership-v1",
        "passed": True,
        "entries": entries,
        "native_split_constraint": "M is P_q8; N_old is (B8_integer-15360)P_q3, evaluated in the same 8+8 split tensor frame as prime_act. No unit-Fock Fhat states are inserted into these operators.",
        "scope": "Exact native split M/N screen of all eight multiplicity-one physical128 tensor radical16 highest source lines. A nonzero witness excludes that line from C_sigma; all256 zero is a source-level membership certificate subject to the archived split-to-physical covariance contract. Right spectator, unit-Fock Fhat, and selector remain open.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (SOURCE, CHARACTER, split.JOIN,
                                      Path(source_api.__file__), Path(mrow.__file__),
                                      Path(nrow.__file__))},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print("receipt", sha(OUT))


if __name__ == "__main__":
    main()
