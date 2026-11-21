#!/usr/bin/env python3
"""Independent ambient N0 correction-row replay for grade12 h7 full-output."""
from __future__ import annotations

import hashlib
import json
from collections import defaultdict
from pathlib import Path

import p06_grade24_h3_f1_probe as pbw_api
import p06_selector_n0_two_highest_row_independent_audit as n0_api
import p06_selector_n1_128_live_total768_unit_rows as inverse_api
import p06_selector_split_to_unit_fock_adapter as rotor_api
import p06_selector_split_to_unit_physical_adapter_audit as physical
import vector_grade14_transverse_scalar_coordinate_charge_dual as join_api

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
SOURCE = BASE / "actual-image-selector-n0-total768-highest-physical-sources.json"
PRODUCER = BASE / "actual-image-curvature-fourform-grade12-h7-full-output-n0-row0-second-preflight.json"
OUT = BASE / "actual-image-curvature-fourform-grade12-h7-full-output-n0-row0-second-independent-audit.json"
ROWS = ((0, 296),)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    source = json.loads(SOURCE.read_text())
    producer = json.loads(PRODUCER.read_text())
    assert source["passed"] and producer["passed"]
    rotor = rotor_api.load_h()
    _, join = join_api.read_join()
    states, starts, sizes, offsets, matrix = pbw_api.load_pbw()
    index = {state: i for i, state in enumerate(states)}
    assert len(source["entries"]) == 2
    summaries = []
    for unit_input, unit_output in ROWS:
        inverse = inverse_api.inverse_phys(unit_input, rotor)
        row = []
        for entry in source["entries"]:
            ket = n0_api.contract(entry["typed_free_records"], inverse, join)
            unit = defaultdict(lambda: [0, 0])
            for (active, radial), value in ket.items():
                for state, coefficient in physical.physical_basis(active, radial, rotor).items():
                    unit[state][0] += coefficient * value[0]
                    unit[state][1] += coefficient * value[1]
            unit = {state: tuple(value) for state, value in unit.items() if value[0] or value[1]}
            result = [0, 0]
            contributions = 0
            for state, value in unit.items():
                source_index = index[state]
                for offset in range(sizes[source_index]):
                    target_index = starts[source_index] + offset
                    if states[target_index] != unit_output:
                        continue
                    raw = matrix[offsets[source_index] + offset]
                    assert raw % 256 == 0
                    factor = raw // 256 + (660 if source_index == target_index else 0)
                    if factor:
                        result[0] += factor * value[0]
                        result[1] += factor * value[1]
                        contributions += 1
            assert result == [0, 0]
            saved = next(item for item in producer["rows"] if item["unit_input_output"] == [unit_input, unit_output])
            saved_sector = next(item for item in saved["sectors"] if item["sector"] == entry["sector"])
            assert len(ket) == saved_sector["split_ket_support"]
            assert saved_sector["Fhat_row"] == ["0", "0"]
            row.append({"sector": entry["sector"], "split_ket_support": len(ket),
                        "unit_ket_support": len(unit), "nonzero_PBW_row_terms": contributions,
                        "selected_Fhat_row": result})
        summaries.append({"unit_input_output": [unit_input, unit_output], "sectors": row})
        print(unit_input, unit_output, row, flush=True)
    report = {
        "schema": "p06-grade12-h7-full-output-n0-row0-second-independent-audit-v1",
        "passed": True,
        "rows": summaries,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (SOURCE, PRODUCER, join_api.JOIN, pbw_api.PBW)},
        "scope": "Independent physical U/Morita source contraction and archived complete PBW selected-row replay for both ambient N0 highest lines on the literal grade12 h7 full-output row0. This covers only the s³N0 correction alternative.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
