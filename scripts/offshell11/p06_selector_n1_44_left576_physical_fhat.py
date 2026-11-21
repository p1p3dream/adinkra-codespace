#!/usr/bin/env python3
"""Correct U_phys unit-Fock Fhat image of the live N1 left576 highest."""
from __future__ import annotations

import hashlib
import json
from collections import defaultdict
from pathlib import Path

import p06_grade24_h3_f1_probe as unit_api
import p06_grade24_h3_right_q_type768_probe as fhat_api
import p06_selector_n1_44_left576_128_source_screen as left44
import p06_selector_n1_44_total768_physical_frame as physical_frame
import p06_selector_split_to_unit_fock_adapter as bridge
import vector_grade14_transverse_scalar_coordinate_charge_dual as split

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
SOURCE = P06 / "actual-image-selector-n1-44-left576-128-source-screen.json"
ADAPTER = P06 / "actual-image-selector-split-to-unit-physical-adapter-independent-audit.json"
OUT = P06 / "actual-image-selector-n1-44-left576-physical-fhat.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    source_receipt = json.loads(SOURCE.read_text())
    assert source_receipt["passed"] and json.loads(ADAPTER.read_text())["passed"]
    entry = next(x for x in source_receipt["entries"]
                 if x["doubled_highest"] == [5, 1, 1, 1])
    phases = json.loads(left44.PHASE.read_text())["abstract_spinor_phase_from_physical"]
    records = left44.source_records(
        [(tuple(pair), spinor, coefficient)
         for pair, spinor, coefficient in entry["highest_seed"]],
        phases, left44.pair_index())
    _, inverse = split.read_join()
    h = bridge.load_h()
    pbw = unit_api.load_pbw()
    inverse_pbw = {state: i for i, state in enumerate(pbw[0])}
    nonzero = []
    for dual in range(256):
        source = left44.fock_source(records, dual, inverse)
        unit = defaultdict(lambda: (0, 0))
        for state, value in source.items():
            for target, factor in physical_frame.basis_phys(state >> 8,
                                                            state & 255, h).items():
                old = unit[target]
                unit[target] = (old[0] + factor * value[0],
                                old[1] + factor * value[1])
        unit = {key: value for key, value in unit.items() if value != (0, 0)}
        images = []
        for part in (0, 1):
            vector = {state: value[part] for state, value in unit.items()
                      if value[part]}
            images.append(fhat_api.left_f_after_t(vector, pbw, inverse_pbw)[0]
                          if vector else {})
        if images[0] or images[1]:
            nonzero.append({"dual": dual, "unit_source_support": len(unit),
                            "Fhat_real_support": len(images[0]),
                            "Fhat_imag_support": len(images[1]),
                            "first_Fhat_real": [min(images[0]), images[0][min(images[0])]]
                            if images[0] else None})
    assert nonzero
    receipt = {
        "schema": "p06-selector-n1-44-left576-physical-fhat-v1",
        "passed": True,
        "radial_duals_checked": 256,
        "nonzero_unit_Fhat_duals": nonzero,
        "scope": "Correct U_phys transported Fhat source image for the physical44 N1 left576 highest, across all 256 radial dual basis columns. Native M/N membership is separate and bound to the saved source receipt. Right-active spectator and total768 Clebsch are separate.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (SOURCE, ADAPTER, split.JOIN, unit_api.PBW)},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(OUT, sha(OUT), [entry["dual"] for entry in nonzero])


if __name__ == "__main__":
    main()
