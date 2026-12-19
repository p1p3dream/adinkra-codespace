#!/usr/bin/env python3
"""Small correlated old-A gauge graph screen on one non-gauge metric cell."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np

import p04_aux_mixed_y_gauge_gate as gate
import p04_new_fermion1408_gamma2_aa_span as aa
from p04_hook_gauge_extension_rank import INDEX, new54_columns

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
OUT = BASE / "hook_stf54_correlated_gauge_screen.json"


def main():
    layout = json.loads((ROOT / "docs/11d-offshell-work/P00/legacy-layouts.json").read_text())["formats"]["QGAUGEP1"]
    bf = np.memmap(ROOT / layout["path"], dtype="<i4", mode="r",
                   offset=layout["arrays"][0]["offset"], shape=(32, 231, 352))
    row = bf[0, 29].astype(np.int64)  # metric h_(2,10), non-gauge at e0
    gauge = next(new54_columns())     # STF offdiagonal h_(1,2)
    hook2_word_cells = []
    for order in gate.HOOK_ORDERS:
        y = [0] * 352
        for key, value in gauge.items():
            gate.accumulate_y(y, "hook2", INDEX[key], order, 0, value)
        hook2_word_cells.append(int(row @ np.asarray(y, dtype=np.int64)))
    assert hook2_word_cells == [0, 60, 60, -60]
    frozen_hook2 = sum(int(c * 160) * z for c, z in zip(aa.OLD_COEFF, hook2_word_cells))
    assert frozen_hook2 == 5040
    hook1_index = gate.INDEX["hook1"].index((1, 2))
    hook1_word_cells = []
    for order in gate.H1_ORDERS:
        y = [0] * 352
        gate.accumulate_y(y, "hook1", hook1_index, order, 0, 1)
        hook1_word_cells.append(int(row @ np.asarray(y, dtype=np.int64)))
    assert len(hook1_word_cells) == 24 and not any(hook1_word_cells)
    # At polynomial momentum degree <=1, a symmetric-traceless 65 parameter
    # can reach only 65 at degree0 and 11+429+275 at degree1.
    assert 11 * 65 == 11 + 429 + 275
    result = {
        "passed": True,
        "gauge_parameter_irrep": "Spin11 symmetric traceless 65",
        "momentum": "e0", "parameter_basis": "STF h_(1,2)",
        "output_cell": "old metric h_(2,10), BF_charge0 Y_charge0",
        "old_boson_gauge_value": 0,
        "hook2_four_order_values": hook2_word_cells,
        "frozen_hook2_numerator_over_160": frozen_hook2,
        "hook1_24_order_values": hook1_word_cells,
        "degree0_lorentz_hom": "65->65 only, hence only existing hook1 copy",
        "degree1_lorentz_hom": "V tensor 65 = 11 + 429 + 275; form1 contraction p^a h_ai vanishes on transverse STF h_(1,2), 429 is the tested hook2 map, 275 is absent from original ten-copy A",
        "conclusion": "No correlated degree(0,1) gauge image inside the original ten-copy A can cancel this non-gauge old metric cell, for any hook1 Y coefficients. This does not exclude higher-degree maps, new auxiliary irreps, compensators, or changed old BF.",
        "legacy_BF_sha256": layout["sha256"],
        "source_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print({k: result[k] for k in ("hook2_four_order_values", "frozen_hook2_numerator_over_160", "hook1_24_order_values")})


if __name__ == "__main__":
    main()
