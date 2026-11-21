#!/usr/bin/env python3
"""Test all ten generic-null candidate total768 corrections on one unit Fhat row."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import p06_grade24_h3_f1_probe as pbw_api
import p06_selector_n1_128_live_total768_unit_rows as operator
import p06_selector_split_to_unit_fock_adapter as raw
import vector_grade14_transverse_scalar_coordinate_charge_dual as split

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
SOURCE = BASE / "actual-image-selector-n1-128-all10-total768-physical-source.json"
CHARACTER = BASE / "actual-image-selector-n1-768-constraint-target-character.json"
OUT = BASE / "actual-image-selector-n1-128-all10-target-row.json"
UNIT_INPUT, UNIT_OUTPUT = 54817, 26898


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    data = json.loads(SOURCE.read_text())
    assert data["passed"] and len(data["entries"]) == 10
    assert json.loads(CHARACTER.read_text())["passed"]
    rotor = raw.load_h()
    _, inverse_join = split.read_join()
    pbw = pbw_api.load_pbw()
    inverse_pbw = {state: index for index, state in enumerate(pbw[0])}
    input_split = operator.inverse_phys(UNIT_INPUT, rotor)
    entries = []
    for source in data["entries"]:
        split_ket = operator.contract(source["free_records"], input_split,
                                      inverse_join, morita_parity=-1)
        unit_support, scale, image = operator.image(split_ket, rotor, pbw, inverse_pbw)
        row = [part.get(UNIT_OUTPUT, 0) for part in image]
        entries.append({"seed_index": source["seed_index"],
                        "abstract_highest_support": source["abstract_highest_support"],
                        "physical_free_records": source["free_record_count"],
                        "split_ket_support": len(split_ket),
                        "unit_ket_support": unit_support,
                        "integer_scale": scale,
                        "Fhat_support_real_imag": [len(part) for part in image],
                        "target_row_real_imag_scaled": row,
                        "first_Fhat_real": [min(image[0]), image[0][min(image[0])]]
                        if image[0] else None})
        print(source["seed_index"], row, len(split_ket), flush=True)
    receipt = {
        "schema": "p06-selector-n1-128-all10-target-row-v1",
        "passed": True,
        "unit_input_output": [UNIT_INPUT, UNIT_OUTPUT],
        "source_lines": len(entries),
        "entries": entries,
        "scope": "Exact selected unit-Fock Fhat row on all ten abstract physical128 by radical16 by right128 total768 highest candidates, with native U_phys and odd×odd Morita sign. Their generic-null constraint target has no total768, but O-integral leading-source liftability and full selector quotient remain open. A nonzero row is a candidate overlap, not a cancellation certificate.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (SOURCE, CHARACTER, pbw_api.PBW,
                          BASE / "actual-image-selector-split-to-unit-physical-adapter-audit.json")},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
