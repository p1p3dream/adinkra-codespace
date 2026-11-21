#!/usr/bin/env python3
"""One abstract 128-by-128 scalar target line, doubled by spinor copy."""

from __future__ import annotations

import hashlib
import json
from collections import defaultdict
from pathlib import Path

import p06_grade24_h3_type768_highest_gate as spin
from p06_selector_n1_128_right128_total768_highest import exact_kernel, add

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
GAMMA = BASE / "coupled_vector_320_abstract_spin9_gamma_v1.json"
SIZE = BASE / "coupled_vector_320_morita_lowtype_size_v1.json"
OUT = BASE / "coupled_vector_320_morita_target_scalar_n0_v1.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def pair_weight(v: int, a: int) -> tuple[int, int, int, int]:
    return tuple(spin.vw(v)[i] + spin.sw(a)[i] for i in range(4))


def main() -> None:
    assert not OUT.exists()
    gamma_receipt = json.loads(GAMMA.read_text())
    sized = json.loads(SIZE.read_text())
    assert gamma_receipt["passed"] and sized["passed"]
    assert sized["by_radical_degree"][0]["target_for_source_even_scalar"] == 2
    gamma = [[[0 for _ in range(16)] for _ in range(16)] for _ in range(9)]
    for v, a, b, value in gamma_receipt["nonzero_gamma_entries"]:
        gamma[v][b][a] = value
    pairs = [(v, a) for v in range(9) for a in range(16)]
    columns = [(v, a, u, b) for v, a in pairs for u, b in pairs
               if all(pair_weight(v, a)[i] + pair_weight(u, b)[i] == 0
                      for i in range(4))]
    assert len(columns) == 464
    rows = defaultdict(dict)
    for column, (v, a, u, b) in enumerate(columns):
        for root in range(4):
            for slot, old, action in ((0, v, spin.vector_raise),
                                      (1, a, spin.spin_raise),
                                      (2, u, spin.vector_raise),
                                      (3, b, spin.spin_raise)):
                moved = action(old, root)
                if moved is None:
                    continue
                new, coefficient = moved if slot in (0, 2) else (moved, 1)
                key = [v, a, u, b]
                key[slot] = new
                add(rows, ("raising", root, *key), column, coefficient)
        for output in range(16):
            add(rows, ("external_gamma_trace", output, u, b), column,
                gamma[v][output][a])
            add(rows, ("physical_gamma_trace", v, a, output), column,
                gamma[u][output][b])
    rank, basis = exact_kernel(rows, len(columns))
    assert rank == 463 and len(basis) == 1
    vector = basis[0]
    assert all(sum(value * vector[j] for j, value in row.items()) == 0
               for row in rows.values())
    support = [[v, a, u, b, coefficient]
               for (v, a, u, b), coefficient in zip(columns, vector) if coefficient]
    assert support
    report = {
        "schema": "coupled-vector-320-morita-target-scalar-n0-v1",
        "passed": True,
        "radical_degree": 0,
        "ambient_weight_zero_columns_per_external_spinor_copy": len(columns),
        "raising_and_gamma_trace_rows": len(rows),
        "exact_rank": rank,
        "scalar_line_per_external_spinor_copy": 1,
        "external_spinor_copies": 2,
        "basis_support_one_copy": support,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (GAMMA, SIZE, Path(spin.__file__),
                                      Path(exact_kernel.__code__.co_filename).resolve(),
                                      Path(__file__))},
        "boundary": "Abstract transverse W320-128 tensor physical128 scalar target at N0. Physical frame/charge-dual, coupled map and DVR valuation not computed.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "columns": len(columns), "rows": len(rows),
                      "rank": rank, "support": len(support)}))


if __name__ == "__main__":
    main()
