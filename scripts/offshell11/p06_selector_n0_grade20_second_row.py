#!/usr/bin/env python3
"""Second h3 row of the two ambient N0 highest correction sources."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import p06_grade24_h3_f1_probe as pbw_api
import p06_selector_n0_two_highest_target_row as source_api
import p06_selector_n1_128_live_total768_unit_rows as operator
import p06_selector_split_to_unit_fock_adapter as rotor_api
import vector_grade14_transverse_scalar_coordinate_charge_dual as split

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
SOURCE = BASE / "actual-image-selector-n0-total768-highest-physical-sources.json"
FIRST = BASE / "actual-image-selector-n0-two-highest-target-row.json"
OUT = BASE / "actual-image-selector-n0-grade20-second-row.json"
INPUT, OUTPUT = 5864, 27070


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    data = json.loads(SOURCE.read_text())
    assert data["passed"] and len(data["entries"]) == 2
    assert json.loads(FIRST.read_text())["passed"]
    rotor = rotor_api.load_h()
    input_split = operator.inverse_phys(INPUT, rotor)
    _, inverse_join = split.read_join()
    pbw = pbw_api.load_pbw()
    inverse_pbw = {state: i for i, state in enumerate(pbw[0])}
    entries = []
    for item in data["entries"]:
        ket = source_api.contract(item["typed_free_records"], input_split, inverse_join)
        unit_support, scale, parts = operator.image(ket, rotor, pbw, inverse_pbw)
        assert not parts[0] and not parts[1]
        entries.append({"sector": item["sector"],
                        "split_ket_support": len(ket),
                        "unit_ket_support": unit_support,
                        "integer_scale": scale,
                        "Fhat_support_real_imag": [len(part) for part in parts],
                        "selected_row_real_imag": [part.get(OUTPUT, 0) for part in parts]})
    receipt = {
        "schema": "p06-selector-n0-grade20-second-row-v1",
        "passed": True,
        "unit_input_output": [INPUT, OUTPUT],
        "entries": entries,
        "scope": "Second selected h3 row for the complete two-line ambient N0 type768 correction space. Both source operators have nonzero kets here but zero full Fhat image. Together with first-row receipt this covers the s times N0 correction option, not N2.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (SOURCE, FIRST, split.JOIN, pbw_api.PBW)},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), entries)


if __name__ == "__main__":
    main()
