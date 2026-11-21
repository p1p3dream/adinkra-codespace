#!/usr/bin/env python3
"""Source-only native split C constraints for physical84 N1 left16."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import defaultdict
from pathlib import Path

import p06_selector_n1_left16_independent_audit as source_api
import vector_grade14_transverse_scalar_coordinate_charge_dual as split
import vector_grade14_strict_source_m_row_exact as mrow
import vector_grade14_strict_source_n_row_exact as nrow

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
SEED = BASE / "actual-image-curvature-fourform-selector-n1-left16-probe.json"
PHASE = BASE / "actual-image-curvature-fourform-grade24-h3-type768-highest.json"
OUT = BASE / "actual-image-selector-n1-84-left16-native-source-membership.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    seed = json.loads(SEED.read_text())
    assert seed["raw_abstract_and_split_arithmetic_passed"]
    phases = json.loads(PHASE.read_text())["abstract_spinor_phase_from_physical"]
    highest = [(tuple(vectors), spinor, coefficient)
               for vectors, spinor, coefficient in seed["highest_seed"]]
    triples = {triple: index for index, triple in
               enumerate(itertools.combinations(range(9), 3))}
    records = source_api.source_records(highest, phases, triples)
    assert len(records) == seed["typed_source_record_count"] == 84
    _, inverse = split.read_join()
    terms = nrow.b8_integer_terms()
    charge = split.charge_dual()
    maximum_source = maximum_q3 = 0
    for dual in range(256):
        source = source_api.fock_source(records, dual, inverse)
        q8 = mrow.project(source, 8)
        q3 = mrow.project(source, 3)
        nold = nrow.subtract_scaled(nrow.b8_apply_int(q3, terms, charge), q3, 15360) if q3 else {}
        assert not q8 and not nold, dual
        maximum_source = max(maximum_source, len(source))
        maximum_q3 = max(maximum_q3, len(q3))
    receipt = {
        "schema": "p06-selector-n1-84-left16-native-source-membership-v1",
        "passed": True,
        "valid_native_split_C_sigma_source_inference": True,
        "valid_null_DVR_leading_source_inference": False,
        "evaluation_frame": "normalized nonnull z frame",
        "typed_source_records": len(records),
        "dual_columns_checked": 256,
        "M_plus_minus_q8_all_zero": True,
        "N_old_all_zero": True,
        "maximum_source_support": maximum_source,
        "maximum_q3_support": maximum_q3,
        "source_contract": "The same native split fock_source coordinates feed M=q8 and N_old=(B8-15360)q3; no split-to-unit adapter or Fhat is used in this source-only receipt.",
        "scope": "Exact native split C_sigma membership of the unique physical84 tensor radical16 left Spin9 type16 highest line in the normalized nonnull z frame, provided the archived physical-to-split join and Spin9 covariance theorem. This does not classify the integral null-DVR leading-source lattice; a separate U_phys join is required for image/selector calculations.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (SEED, PHASE, split.JOIN, Path(source_api.__file__),
                          Path(mrow.__file__), Path(nrow.__file__))},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
