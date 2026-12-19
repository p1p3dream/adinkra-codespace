#!/usr/bin/env python3
"""Independent direct-row replay of the abstract N0 target scalar line."""

from __future__ import annotations

import hashlib
import json
from collections import defaultdict
from pathlib import Path

import p06_grade24_h3_type768_highest_gate as spin

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
GAMMA = BASE / "coupled_vector_320_abstract_spin9_gamma_v1.json"
TARGET = BASE / "coupled_vector_320_morita_target_scalar_n0_v1.json"
OUT = BASE / "coupled_vector_320_morita_target_scalar_n0_independent_v1.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def residual(terms, gamma):
    out = defaultdict(int)
    for v, a, u, b, coefficient in terms:
        weight = tuple(spin.vw(v)[i] + spin.sw(a)[i] +
                       spin.vw(u)[i] + spin.sw(b)[i] for i in range(4))
        assert weight == (0, 0, 0, 0)
        for root in range(4):
            for slot, old, action in ((0, v, spin.vector_raise),
                                      (1, a, spin.spin_raise),
                                      (2, u, spin.vector_raise),
                                      (3, b, spin.spin_raise)):
                moved = action(old, root)
                if moved is not None:
                    new, scale = moved if slot in (0, 2) else (moved, 1)
                    key = [v, a, u, b]
                    key[slot] = new
                    out["raising", root, *key] += coefficient * scale
        for c in range(16):
            out["external_trace", c, u, b] += coefficient * gamma[v][c][a]
            out["physical_trace", v, a, c] += coefficient * gamma[u][c][b]
    return {key: value for key, value in out.items() if value}


def main() -> None:
    assert not OUT.exists()
    g, t = json.loads(GAMMA.read_text()), json.loads(TARGET.read_text())
    assert g["passed"] and t["passed"]
    gamma = [[[0 for _ in range(16)] for _ in range(16)] for _ in range(9)]
    for v, a, b, value in g["nonzero_gamma_entries"]:
        gamma[v][b][a] = value
    terms = t["basis_support_one_copy"]
    assert len(terms) == 464 and not residual(terms, gamma)
    mutant = [row.copy() for row in terms]
    mutant[0][4] += 1
    assert residual(mutant, gamma)
    report = {
        "schema": "coupled-vector-320-morita-target-scalar-n0-independent-v1",
        "passed": True,
        "source_terms": len(terms),
        "all_weight_raising_and_double_gamma_trace_residuals_zero": True,
        "one_coefficient_mutation_detected": True,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (GAMMA, TARGET, Path(spin.__file__), Path(__file__))},
        "boundary": "Independent abstract target-basis replay. Physical-frame join and coupled source image still open.",
    }
    OUT.write_text(json.dumps(report, sort_keys=True, indent=2) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "terms": len(terms), "mutation": True}))


if __name__ == "__main__":
    main()
