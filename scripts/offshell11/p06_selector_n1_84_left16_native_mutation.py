#!/usr/bin/env python3
"""One-record N_old mutation control for the native left16 source."""
from __future__ import annotations

import hashlib
import itertools
import json
from pathlib import Path

import p06_selector_n1_left16_independent_audit as source_api
import vector_grade14_transverse_scalar_coordinate_charge_dual as split
import vector_grade14_strict_source_m_row_exact as mrow
import vector_grade14_strict_source_n_row_exact as nrow

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
SOURCE = BASE / "actual-image-selector-n1-84-left16-native-source-membership.json"
SEED = BASE / "actual-image-curvature-fourform-selector-n1-left16-probe.json"
PHASE = BASE / "actual-image-curvature-fourform-grade24-h3-type768-highest.json"
OUT = BASE / "actual-image-selector-n1-84-left16-native-mutation.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert json.loads(SOURCE.read_text())["passed"]
    seed = json.loads(SEED.read_text())
    phases = json.loads(PHASE.read_text())["abstract_spinor_phase_from_physical"]
    triples = {triple: index for index, triple in
               enumerate(itertools.combinations(range(9), 3))}
    records = source_api.source_records(
        [(tuple(vectors), spinor, coefficient)
         for vectors, spinor, coefficient in seed["highest_seed"]], phases, triples)
    key = min(records)
    records[key] += 1
    _, inverse = split.read_join()
    source = source_api.fock_source(records, 63, inverse)
    q8 = mrow.project(source, 8)
    q3 = mrow.project(source, 3)
    residual = nrow.subtract_scaled(nrow.b8_apply_int(q3, nrow.b8_integer_terms(),
                                                       split.charge_dual()), q3, 15360)
    assert not q8 and len(residual) == 196
    first = [min(residual), *residual[min(residual)]]
    assert first == [1022, 0, 8357765839847424000]
    receipt = {
        "schema": "p06-selector-n1-84-left16-native-mutation-v1",
        "passed": True,
        "mutated_physical_radical_record": [*key, "+1"],
        "dual_column": 63,
        "M_q8_support": len(q8),
        "N_old_support": len(residual),
        "first_N_old_cell": first,
        "scope": "Mutation sensitivity of the physical84 left16 native source-only M/N scan. No Fhat or selector inference.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (SOURCE, SEED, PHASE, split.JOIN)},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
