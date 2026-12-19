#!/usr/bin/env python3
"""Independent exact native C_sigma audit of eight physical128 N1 lines."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import p06_selector_n1_44_left576_128_source_screen as source_api
import p06_selector_n1_left768_independent_audit as direct_n
import vector_grade14_strict_source_m_row_exact as mrow
import vector_grade14_strict_source_n_row_exact as nrow
import vector_grade14_transverse_scalar_coordinate_charge_dual as split

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
TYPED = P06 / "actual-image-selector-n1-128-physical-source.json"
PRODUCER = P06 / "actual-image-selector-n1-128-source-membership.json"
OUT = P06 / "actual-image-selector-n1-128-membership-independent-audit.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    typed = json.loads(TYPED.read_text())
    prior = json.loads(PRODUCER.read_text())
    assert typed["passed"] and prior["passed"]
    assert len(typed["sources"]) == len(prior["entries"]) == 8
    _, inverse = split.read_join()
    terms = nrow.b8_integer_terms()
    charge = split.charge_dual()
    entries = []
    for item, expected in zip(typed["sources"], prior["entries"]):
        assert item["doubled_highest"] == expected["doubled_highest"]
        records = {(128 + physical, radical): (real, imag)
                   for physical, radical, real, imag in item["physical_free_records"]}
        witness = expected["first_constraint_witness"]
        chosen = list(range(256)) if witness is None else [witness["dual"]]
        first = None
        max_source = max_q3 = 0
        for dual in chosen:
            source = source_api.fock_source(records, dual, inverse)
            q8 = mrow.project(source, 8) if source else {}
            q3 = mrow.project(source, 3) if source else {}
            # Independent B8 word accumulation on the five nonzero-witness
            # lines; use the exact full-row operator on all256 survivors.
            nold = (direct_n.n_old(q3, terms, charge) if witness is not None
                    else nrow.subtract_scaled(nrow.b8_apply_int(q3, terms, charge),
                                              q3, 15360)) if q3 else {}
            max_source = max(max_source, len(source))
            max_q3 = max(max_q3, len(q3))
            if q8 or nold:
                first = {"dual": dual, "M_q8_support": len(q8),
                         "N_old_support": len(nold),
                         "first_M": [min(q8), *q8[min(q8)]] if q8 else None,
                         "first_N_old": [min(nold), *nold[min(nold)]] if nold else None}
                break
        if witness is None:
            assert first is None and len(chosen) == 256
            assert max_source == expected["maximum_source_support"]
            assert max_q3 == expected["maximum_q3_support"]
        else:
            assert first == witness
        entries.append({"doubled_highest": item["doubled_highest"],
                        "columns_checked": len(chosen),
                        "all256_zero": witness is None,
                        "exact_witness": first,
                        "maximum_source_support": max_source,
                        "maximum_q3_support": max_q3})
        print(item["doubled_highest"], "checked", len(chosen),
              "allzero", witness is None, flush=True)
    assert [entry["doubled_highest"] for entry in entries if entry["all256_zero"]] == [
        [4, 2, 0, 0], [2, 2, 0, 0], [2, 0, 0, 0]]
    receipt = {
        "schema": "p06-selector-n1-128-membership-independent-audit-v1",
        "passed": True,
        "entries": entries,
        "surviving_reduced_left_types": [[4, 2, 0, 0], [2, 2, 0, 0], [2, 0, 0, 0]],
        "scope": "Full256 native M/N zero replay for the three physical128 N1 highest survivors, plus independent direct B8 word accumulation at exact first witnesses for five excluded lines. This is source-level left-factor membership, not right-spectator coupling or selector cancellation.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (TYPED, PRODUCER, split.JOIN,
                                      split.WEYL / "receipt.json")},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(OUT, sha(OUT))


if __name__ == "__main__":
    main()
