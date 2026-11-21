#!/usr/bin/env python3
"""Exact seven geometric grade16 split-source jets on one regular A'."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as base
from p06_curvature_fourform_grade24_selector_weight_preflight import combine, form_source, sign, wedge_l

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
OUT = BASE / "actual-image-curvature-fourform-grade16-geometric-common-parameter-jets.json"
MANIFEST = BASE / "actual-image-curvature-fourform-grade16-regular-manifest.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def lift(source: dict[int, int], power: int) -> dict[int, int]:
    state = source
    for divisor in range(1, power + 1):
        state = wedge_l(state, divisor)
    return state


def profile(jets: list[dict[int, int]]):
    blocks = {}
    for order, jet in enumerate(jets):
        for mask, value in jet.items():
            radical = (mask & 65535).bit_count()
            h = 2 * order + radical
            blocks.setdefault(h, {})[mask] = blocks.setdefault(h, {}).get(mask, 0) + value
    blocks = {h: {m: v for m, v in state.items() if v} for h, state in blocks.items()}
    return {str(h): {"terms": len(state), "radical_degrees": sorted({(m & 65535).bit_count() for m in state}),
                     "max_abs": max(map(abs, state.values()))} for h, state in sorted(blocks.items()) if state}


def main() -> None:
    manifest = json.loads(MANIFEST.read_text())
    assert manifest["passed"]
    gb = base.GAMMA.read_bytes()
    gamma = np.frombuffer(gb, dtype="<i2", count=11 * 32 * 32, offset=72).astype(np.int64).reshape(11, 32, 32)
    charge = np.zeros((32, 32), dtype=np.int64)
    for i in range(32):
        charge[i, 31 - i] = sign(i)
    v4 = form_source(gamma, charge, (6, 7, 8, 9), 16)
    w4 = form_source(gamma, charge, (1, 7, 8, 9), 16)
    b3 = form_source(gamma, charge, (7, 8, 9), 8)
    assert v4 == {(1 << 30) | (1 << 31): -16}
    assert w4 == {(1 << 14) | (1 << 15): -16}
    assert len(b3) == 2
    # Each jets list encodes 2*T(A') at p(s)=v1+s*w1 and A'=w1 wedge B.
    # i_p A'=B/2 and p wedge i_p A'=(v1+s*w1) wedge B/2.
    laws = [
        ("q1-theta18-00100", [lift(b3, 6)]),
        ("q2-theta20-00010", [lift(v4, 5), lift(w4, 5)]),
        ("q3-theta22-00100", [{}, lift(b3, 4)]),
        ("q4-theta24-00010", [{}, lift(v4, 3), lift(w4, 3)]),
        ("q5-theta26-00100", [{}, {}, lift(b3, 2)]),
        ("q6-theta28-00010", [{}, {}, lift(v4, 1), lift(w4, 1)]),
        ("q7-theta30-00100", [{}, {}, {}, b3]),
    ]
    rows = []
    for entry, (name, jets) in zip(manifest["available_geometric_columns"], laws):
        assert entry["name"] == name
        assert all(mask.bit_count() == entry["formal_degree"] for jet in jets for mask in jet)
        rows.append({"name": name, "source_law": entry["formula"],
                     "s_jet_supports": [len(jet) for jet in jets],
                     "h_blocks": profile(jets),
                     "lowest_h": min(map(int, profile(jets)))})
    receipt = {
        "schema": "p06-grade16-geometric-common-parameter-jets-v1", "passed": True,
        "source_scale": "2*T(A')",
        "parameter": "A'=w1 wedge B, B=v2 wedge v3 wedge v4, p=v1+s w1, s=p², i_p A'=B/2",
        "rows": rows, "manifest_sha256": sha(MANIFEST), "gamma_sha256": sha(base.GAMMA),
        "scope": "Exact split-source jets and radical filtration for seven geometric maps. No right-Q/Fhat selector or six additional channel contributions yet.",
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
