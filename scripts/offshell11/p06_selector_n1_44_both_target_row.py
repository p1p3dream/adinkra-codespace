#!/usr/bin/env python3
"""Both physical44 N1 total768 highest lines at the selected unit input."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import p06_selector_n1_44_total768_physical_frame as frame
import p06_selector_n1_44_left576_128_source_screen as left44
import p06_selector_split_to_unit_fock_adapter as rotor_api
import vector_grade14_transverse_scalar_coordinate_charge_dual as split

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
HIGHEST = BASE / "actual-image-selector-n1-44-right84-total768-highest.json"
PHASE = BASE / "actual-image-curvature-fourform-grade24-h3-type768-highest.json"
OUT = BASE / "actual-image-selector-n1-44-both-target-row.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    highest = json.loads(HIGHEST.read_text())
    assert highest["passed"] and len(highest["highest_seeds"]) == 2
    phases = json.loads(PHASE.read_text())["abstract_spinor_phase_from_physical"]
    index = left44.pair_index()
    _, inverse = split.read_join()
    rotor = rotor_api.load_h()
    source = frame.inverse_phys(54817, rotor)
    entries = []
    for i, seed in enumerate(highest["highest_seeds"]):
        records = frame.physical_records(seed, phases)
        ket = frame.contract_operator(records, source, index, inverse)
        assert not ket
        control = frame.contract_operator(records, {(3, 127): 1}, index, inverse)
        entries.append({"index": i, "abstract_support": len(seed),
                        "typed_records": len(records), "split_ket_support": len(ket),
                        "control_split_input": [3, 127],
                        "control_split_ket_support": len(control)})
    receipt = {
        "schema": "p06-selector-n1-44-both-target-row-v1",
        "passed": True,
        "unit_input": 54817,
        "inverse_input_split_support": len(source),
        "entries": entries,
        "scope": "Both physical44 by radial16 by right84 abstract total768 highest lines have zero Morita split ket on one literal unit input under U_phys. No C_sigma or null-DVR liftability inference.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (HIGHEST, PHASE, split.JOIN)},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), entries)


if __name__ == "__main__":
    main()
