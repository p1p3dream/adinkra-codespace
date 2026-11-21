#!/usr/bin/env python3
"""Cross-check h6 two-stage exterior adjoint and project its row to selected2."""
from __future__ import annotations

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as fock
from p06_grade14_h8_q1_dual_target_probe import read
from p06_grade16_aux_hook_independent_audit import reconstruct
from p06_grade18_hook_common_parameter_jets import formal_from_theta
from p06_psi_gamma_traceless_highest import source_step
from p06_grade12_h15_h17_pair_rotor_independent_audit import selected_radical


ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
DUAL = P06 / "actual-image-curvature-fourform-grade10-h6-two-rotor-dual-independent-v1.json"
SOURCES = P06 / "actual-image-curvature-fourform-grade10-q3-theta16-primitive-sources.json"
SPLIT_DUAL = P06 / "actual-image-curvature-fourform-grade10-h6-primitive-one-row-dual-n6-0-578.bin"
H4 = P06 / "actual-image-curvature-fourform-grade10-selected8-h4-fulloutput-independent-v1.json"
H4_BINDER = P06 / "actual-image-curvature-fourform-grade10-selected8-h4-six-row-necessary-binder-v1.json"
SELECTED8 = P06 / "actual-image-curvature-fourform-grade10-selected11-all-image-factors-final-binder-v1.json"
SELECTED11 = P06 / "actual-image-curvature-fourform-grade10-h14-two-row-necessary-binder-v1.json"
OUT = P06 / "actual-image-curvature-fourform-grade10-h6-two-rotor-projection-independent-v1.json"


def sha(path: Path) -> str:
    return sha256(path.read_bytes()).hexdigest()


def main() -> None:
    assert not OUT.exists()
    dual, sources, h4, h4_binder, selected8, selected11 = [json.loads(p.read_text()) for p in
        (DUAL, SOURCES, H4, H4_BINDER, SELECTED8, SELECTED11)]
    assert all(x["passed"] for x in (dual, sources, h4, h4_binder, selected8, selected11))
    split_dual = read(SPLIT_DUAL, b"P06F14O1")
    gamma = np.frombuffer(fock.GAMMA.read_bytes(), dtype="<i2", count=11*32*32,
                          offset=72).astype(np.int64).reshape(11, 32, 32)
    h = np.eye(32, dtype=np.int64) + gamma[0] @ (gamma[1] + gamma[6])
    signs = [int(h[16+i, i]) for i in range(16)]
    rows = []
    for item, check in zip(sources["entries"], dual["rows"]):
        path = ROOT / item["payload"]
        assert sha(path) == item["payload_sha256"]
        theta = reconstruct(read(path, b"P06PSGH1"), 16, -1)
        for root in (2, 1, 0):
            theta = source_step(theta, root, False)
        formal = formal_from_theta(theta, 16)
        meta, numerator = selected_radical(formal, 6, signs, materialize=True)
        assert numerator is not None and all(v % 2 == 0 for v in numerator.values())
        split = {m: v // 2 for m, v in numerator.items() if v}
        value = sum(v * split_dual.get(m, 0) for m, v in split.items())
        assert value % 256 == 0
        value //= 256
        assert value == check["two_rotor_raw_target_value"]
        rows.append({"name": item["name"], "split_support": len(split),
                     "split_dual_support": len(split_dual), "split_pair_groups": meta["groups"],
                     "one_stage_split_pairing": value,
                     "two_stage_formal_pairing": check["two_rotor_raw_target_value"]})
        print(item["name"], value, flush=True)
    values = [Fraction(r["one_stage_split_pairing"]) for r in rows]
    branches = {}
    for sign in ("plus", "minus"):
        two = [[Fraction(x) for x in row] for row in h4_binder["branches"][sign]["remaining_selected8_basis"]]
        eight = [[Fraction(x) for x in row] for row in selected8["branches"][sign]["source_kernel_basis"]]
        eleven = [[Fraction(x) for x in row] for row in selected11["branches"][sign]["remaining_full38_source_basis"]]
        four = [[sum(two[i][k] * eight[k][l] * eleven[l][j]
                     for k in range(8) for l in range(11)) for j in range(4,8)] for i in range(2)]
        target = [sum(four[i][j] * values[j] for j in range(4)) for i in range(2)]
        assert any(target)
        branches[sign] = {"full38_source_indices": [4,5,6,7],
                          "source_coefficients": [[str(x) for x in row] for row in four],
                          "selected2_raw_row_0_to_578": [str(x) for x in target],
                          "rank_on_selected2": 1}
    result = {"schema": "p06-grade10-h6-two-rotor-projection-independent-v1", "passed": True,
              "row": [0,578], "primitive_values": rows, "branches": branches,
              "h4_one_stage_calibration": "The already audited h4 source split-to-unit stage includes all eleven per-channel row54817-to26898 calibrations. Here the same split dual pairs with four freshly reconstructed h6 split jets, and the second inverse-transpose stage separately gives identical values.",
              "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in
                               (DUAL, SOURCES, SPLIT_DUAL, H4, H4_BINDER, SELECTED8, SELECTED11, fock.GAMMA)},
              "scope": "One h6 literal raw row is nonzero on the certified selected2 source residual. Ambient h5 correction and other h6 source/target rows remain open."}
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT), flush=True)


if __name__ == "__main__":
    main()
