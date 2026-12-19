#!/usr/bin/env python3
"""Exact physical84 N1 left432/left128 highest and native split C screens."""
from __future__ import annotations

import hashlib
import itertools
import json
from pathlib import Path

import p06_fourform_selector_n1_left16_probe as raising
import p06_grade18_h3_type768_highest as root_actions
import p06_selector_n1_left16_independent_audit as source_api
import vector_grade14_transverse_scalar_coordinate_charge_dual as split
import vector_grade14_strict_source_m_row_exact as mrow
import vector_grade14_strict_source_n_row_exact as nrow

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
PHASE = BASE / "actual-image-curvature-fourform-grade24-h3-type768-highest.json"
CHARACTER = BASE / "actual-image-selector-n1-complete-left-character.json"
OUT = BASE / "actual-image-selector-n1-84-left432-128-source-screen.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def highest(target: tuple[int, ...]):
    columns = [(vectors, spinor)
               for vectors in itertools.combinations(range(9), 3)
               for spinor in range(16)
               if tuple(sum(root_actions.vw(v)[i] for v in vectors)
                        + root_actions.sw(spinor)[i] for i in range(4)) == target]
    images = [[raising.raise_one(column, root) for column in columns] for root in range(4)]
    rows = []
    for block in images:
        labels = sorted(set().union(*(set(column) for column in block)))
        rows.extend([[column.get(label, 0) for column in block] for label in labels])
    rank, kernel = root_actions.rref_nullspace(rows, len(columns))
    assert len(kernel) == 1 and rank + 1 == len(columns)
    seed = [(columns[i][0], columns[i][1], value)
            for i, value in enumerate(kernel[0]) if value]
    assert all(sum(value * raising.raise_one((vectors, spinor), root).get(label, 0)
                   for vectors, spinor, value in seed) == 0
               for root in range(4)
               for label in set().union(*(set(raising.raise_one((v, s), root))
                                          for v, s, _ in seed)))
    mutated = [(vectors, spinor, value + (i == 0))
               for i, (vectors, spinor, value) in enumerate(seed)]
    assert any(sum(value * raising.raise_one((vectors, spinor), root).get(label, 0)
                   for vectors, spinor, value in mutated) != 0
               for root in range(4)
               for label in set().union(*(set(raising.raise_one((v, s), root))
                                          for v, s, _ in mutated)))
    return columns, rows, rank, seed


def main() -> None:
    assert json.loads(CHARACTER.read_text())["passed"]
    phases = json.loads(PHASE.read_text())["abstract_spinor_phase_from_physical"]
    triples = {triple: i for i, triple in enumerate(itertools.combinations(range(9), 3))}
    _, inverse_join = split.read_join()
    terms = nrow.b8_integer_terms()
    charge = split.charge_dual()
    entries = []
    for target, expected in (((3, 3, 1, 1), (3, 2, 3, 20)),
                             ((3, 1, 1, 1), (9, 8, 9, 42))):
        columns, rows, rank, seed = highest(target)
        assert (len(columns), rank, len(seed)) == expected[:3]
        records = source_api.source_records(seed, phases, triples)
        assert len(records) == expected[3]
        diagnostics = []
        for dual in (3, 7, 15, 31, 63, 127, 255):
            split_source = source_api.fock_source(records, dual, inverse_join)
            q8 = mrow.project(split_source, 8)
            q3 = mrow.project(split_source, 3)
            nold = nrow.subtract_scaled(nrow.b8_apply_int(q3, terms, charge), q3, 15360) if q3 else {}
            diagnostics.append({"dual": dual, "source_support": len(split_source),
                                "M_q8_support": len(q8), "q3_support": len(q3),
                                "N_old_support": len(nold),
                                "first_M": [min(q8), *q8[min(q8)]] if q8 else None,
                                "first_N_old": [min(nold), *nold[min(nold)]] if nold else None,
                                "targeted_N_old": [key, *nold[key]]
                                if (key := (56096 if target[1] == 3 else 16256)) in nold
                                else None})
        by_dual = {item["dual"]: item for item in diagnostics}
        assert by_dual[63]["N_old_support"] == (162 if target[1] == 3 else 160)
        if target[1] == 3:
            assert by_dual[63]["targeted_N_old"] == [56096, 66862126718779392000, 0]
        else:
            assert by_dual[63]["targeted_N_old"] == [16256, 702052330547183616000, 0]
            assert by_dual[127]["M_q8_support"] == 128
        entries.append({"doubled_highest": list(target), "weight_columns": len(columns),
                        "raising_rows": len(rows), "raising_rank": rank,
                        "highest_seed": [[list(v), s, c] for v, s, c in seed],
                        "typed_physical84_records": len(records),
                        "raising_mutation_detected": True,
                        "native_split_constraint_diagnostics": diagnostics})
    receipt = {
        "schema": "p06-selector-n1-84-left432-128-source-screen-v1",
        "passed": True,
        "entries": entries,
        "scope": "Exact physical84 tensor radical16 highest seeds and seven native split-frame M/N columns. The unique left432 line has a nonzero N_old witness. The physical84 left128 line also has nonzero M/N, but a second left128 copy exists in physical44 tensor radical16, so no full left128 isotypic exclusion follows. Full right-spectator and unit-Fhat correction images remain open.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (PHASE, CHARACTER, split.JOIN,
                                      Path(root_actions.__file__), Path(source_api.__file__),
                                      Path(mrow.__file__), Path(nrow.__file__))},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
