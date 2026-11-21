#!/usr/bin/env python3
"""Independent bounded replay of the grade16 h3 two-row hook restriction."""
from __future__ import annotations

import hashlib
import json
import struct
from collections import defaultdict
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as pbw_api
import p06_grade24_h3_right_q_type768_probe as q_api
from p06_selector_exterior_block_rotor import transform

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
PRODUCER = BASE / "actual-image-curvature-fourform-grade16-h3-hook-necessary-rank.json"
Q3_JETS = BASE / "actual-image-curvature-fourform-grade16-q1-q3-common-parameter-jets.json"
Q5_JETS = BASE / "actual-image-curvature-fourform-grade16-aux-hook-common-jets.json"
FULL13 = BASE / "actual-image-curvature-fourform-grade16-full13-stream-rank.json"
N2_SECOND = BASE / "actual-image-curvature-fourform-grade16-h3-6169-n2-independent-audit.json"
N0_SECOND = BASE / "actual-image-curvature-fourform-grade16-h3-6169-n0-row-screen.json"
N0_FIRST = BASE / "actual-image-selector-n0-two-highest-target-row.json"
OUT = BASE / "actual-image-curvature-fourform-grade16-h3-hook-necessary-independent-audit.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_sparse(path: Path) -> dict[int, int]:
    blob = path.read_bytes()
    assert blob[:8] == b"P06H16J1"
    n = struct.unpack_from("<I", blob, 8)[0]
    assert len(blob) == 12 + 12*n
    result = dict(struct.unpack_from("<Iq", blob, 12 + 12*i) for i in range(n))
    assert len(result) == n
    return result


def main() -> None:
    primary = json.loads(PRODUCER.read_text())
    q3 = json.loads(Q3_JETS.read_text())
    q5 = json.loads(Q5_JETS.read_text())
    full = json.loads(FULL13.read_text())
    n2 = json.loads(N2_SECOND.read_text())
    n0a = json.loads(N0_FIRST.read_text())
    n0b = json.loads(N0_SECOND.read_text())
    assert all(d["passed"] for d in (primary, q3, q5, full, n2, n0a, n0b))
    assert len(n2["entries"]) == 4 and all(e["all_rows_zero"] for e in n2["entries"])
    assert all(e["Fhat_support_real_imag"] == [0, 0] for e in n0b["entries"])
    gamma_blob = pbw_api.GAMMA.read_bytes()
    assert gamma_blob[:8] == b"SQPGATE1"
    gamma = np.frombuffer(gamma_blob, dtype="<i2", count=11*32*32,
                          offset=72).astype(np.int64).reshape(11, 32, 32)
    forward = np.eye(32, dtype=np.int64) + gamma[0] @ (gamma[1] + gamma[6])
    pbw = pbw_api.load_pbw()
    inverse = {state: i for i, state in enumerate(pbw[0])}
    rows = ((54817, 26898), (6169, 5739))
    sources = []
    for label, copy, data, height in (("q3", 1, q3, 3), ("q3", 3, q3, 3),
                                      ("q5", 1, q5, 3)):
        if label == "q3":
            entry = next(e for e in data["rows"] if e["label"] == f"q3-20100-copy{copy}")
            block = next(b for b in entry["blocks"] if b["height"] == height)
            path = ROOT / block["payload"]
            expected = block["payload_sha256"]
            factor = 1
        else:
            entry = next(e for e in data["entries"] if e["label"] == "20100" and e["copy"] == copy)
            block = next(b for b in entry["blocks"] if b["height"] == height)
            path = ROOT / block["split_payload"]
            expected = block["split_payload_sha256"]
            factor = 16
        assert sha(path) == expected
        unit = transform(read_sparse(path), forward)
        prepared = pbw_api.terms(sorted(unit.items()))
        targets = []
        for unit_input, unit_output in rows:
            after = defaultdict(int)
            for source_state, right_coefficient in q_api.right_charge_input(unit_input).items():
                for state, coefficient in pbw_api.source_action(source_state, prepared).items():
                    after[state] += right_coefficient * coefficient
            image, _ = q_api.left_f_after_t({k:v for k,v in after.items() if v}, pbw, inverse)
            targets.append(factor * image.get(unit_output, 0))
        sources.append({"label": label, "copy": copy, "common_scale_factor": factor,
                        "target_rows": targets, "unit_terms": len(unit)})
    raw = [[entry["target_rows"][row] for entry in sources] for row in range(2)]
    assert raw == primary["raw_q3copy1_q3copy3_q5_rows"]
    branches = {}
    for branch in ("plus", "minus"):
        basis = full["branch_results"][branch]["integer_kernel_basis"]
        assert len(basis) == 10 and all(len(v) == 13 for v in basis)
        target = [[sum(raw[i][j] * v[k] for j,k in enumerate((8,9,12)))
                   for v in basis] for i in range(2)]
        assert target == primary["full10_kernel_rows_by_branch"][branch]
        branches[branch] = target
    determinant = branches["plus"][0][5] * branches["plus"][1][6]
    assert determinant == -625065973807841280000
    receipt = {
        "schema": "p06-grade16-h3-hook-necessary-independent-audit-v1",
        "passed": True,
        "primary_sha256": sha(PRODUCER),
        "source_target_rows": sources,
        "full10_kernel_rows_by_branch": branches,
        "rank2_minor_K5_K6": determinant,
        "N2_second_row_full_weight_zero": True,
        "s_N0_second_row_full_Fhat_zero": True,
        "scope": "Separate exact sparse-source, rotor, right-Q then T then left-Fhat replay of two h3 rows and independent kernel multiplication. The second N2 and sN0 correction zeros are bound to their separate receipts; first-row corrections and q4 h1 are bound in the primary. These are necessary grade16 conditions only, not a full selector verdict.",
        "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in
                         (Q3_JETS, Q5_JETS, FULL13, N2_SECOND, N0_SECOND, N0_FIRST,
                          pbw_api.PBW, pbw_api.GAMMA)},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), determinant)


if __name__ == "__main__":
    main()
