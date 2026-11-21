#!/usr/bin/env python3
"""Exact selected full-ten-copy gauge-return rows on the seven-irrep W320 envelope."""
from __future__ import annotations

import hashlib
import itertools
import json
import mmap
import struct
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import p04_aux_mixed_y_gauge_gate as gate
from p04_aux330_composition_screen import ETA

BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
OUT = BASE / "w320_allaux_gauge_selected_exact_v1.json"
LAYOUT = ROOT / "docs/11d-offshell-work/P00/legacy-layouts.json"
REVERSE = BASE / "w320_reverse_spatial_full_v2.json"


def sha(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def insert(basis: dict[int, list[Fraction]], row: list[int]) -> int | None:
    work = [Fraction(x) for x in row]
    for pivot in sorted(basis):
        if work[pivot]:
            factor = work[pivot]
            work = [x - factor * y for x, y in zip(work, basis[pivot])]
    pivot = next((j for j, x in enumerate(work) if x), None)
    if pivot is not None:
        factor = work[pivot]
        basis[pivot] = [x / factor for x in work]
    return pivot


def main() -> None:
    assert json.loads(REVERSE.read_text())["passed"]
    labels = [("form0", 0, 0)]
    labels += [(name, copy, q) for name in ("form1", "form2", "form3")
               for copy in (0, 1) for q in range(6)]
    labels += [(name, 0, q) for name, orders in
               (("hook1", gate.H1_ORDERS), ("hook2", gate.HOOK_ORDERS),
                ("hook3", gate.HOOK_ORDERS)) for q in range(len(orders))]
    assert len(labels) == 69
    layout = json.loads(LAYOUT.read_text())["formats"]["QGAUGEP1"]
    source = ROOT / layout["path"]
    assert sha(source) == layout["sha256"]
    offset = next(a["offset"] for a in layout["arrays"] if a["name"] == "BF")
    triples = list(itertools.combinations(range(11), 3))
    spatial = [66 + i for i, t in enumerate(triples) if t[0] > 0]
    assert len(spatial) == 120

    # Directly precompute the integer numerator of BF P320 on every spatial
    # old-A3 output.  No floating point or source-vector materialization.
    weights = []
    with source.open("rb") as f, mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_READ) as raw:
        for return_charge in range(32):
            for boson in spatial:
                start = (return_charge * 231 + boson) * 352
                bf = [struct.unpack_from("<i", raw, offset + 4 * (start + i))[0]
                      for i in range(352)]
                adjoint = [sum(bf[32 * u + gate.G[u][spin][0]]
                               * ETA[u] * gate.G[u][spin][1] for u in range(11))
                           for spin in range(32)]
                row = []
                for index, value in enumerate(bf):
                    u, spin = divmod(index, 32)
                    target, sign = gate.G[u][spin]
                    z = 11 * value - sign * adjoint[target]
                    if z:
                        row.append((index, z))
                weights.append((return_charge, boson, row))
    assert len(weights) == 32 * 120

    gauge_tuples = [(0, 0, 0), (0, 0, 17), (0, 1, 0), (1, 0, 0),
                    (17, 0, 0), (0, 17, 0), (0, 0, 1), (1, 1, 1),
                    (7, 13, 23), (13, 7, 23)]
    basis: dict[int, list[Fraction]] = {}
    pivot_rows = []
    progression = []
    digest = hashlib.sha256()
    checked = 0
    for alpha, beta, epsilon in gauge_tuples:
        raw_sources = []
        for name, copy, order_index in labels:
            out = [0] * 352
            if name == "form0":
                got, sign = gate.form_pair((0,), epsilon)
                if got == beta:
                    out[alpha] = sign
            else:
                orders = (gate.FORM_ORDERS if name.startswith("form") else
                          gate.H1_ORDERS if name == "hook1" else gate.HOOK_ORDERS)
                for kind, index, value in gate.sources(name, epsilon, beta):
                    if kind == copy:
                        gate.accumulate_y(out, name, index, orders[order_index], alpha, value)
            raw_sources.append([(i, z) for i, z in enumerate(out) if z])
        before = len(basis)
        for return_charge, boson, weight in weights:
            # Sparse source cells and sparse projected-return weights.
            weighted = dict(weight)
            row = [sum(z * weighted.get(i, 0) for i, z in source_row)
                   for source_row in raw_sources]
            assert len(row) == 69
            digest.update((",".join(map(str, row)) + "\n").encode())
            pivot = insert(basis, row)
            if pivot is not None:
                pivot_rows.append([alpha, beta, epsilon, return_charge, boson, pivot])
            checked += 1
        progression.append([list((alpha, beta, epsilon)), before, len(basis)])
    assert checked == 10 * 32 * 120
    assert [x[2] for x in progression] == [3, 5, 8, 8, 10, 10, 10, 10, 10, 10]

    reverse_row = [0] * len(labels)
    for q, value in enumerate((-24, 12, 24, -12, 0, 0)):
        reverse_row[labels.index(("form1", 1, q))] = value
    remainder = [Fraction(z) for z in reverse_row]
    for pivot in sorted(basis):
        if remainder[pivot]:
            factor = remainder[pivot]
            remainder = [x - factor * y for x, y in zip(remainder, basis[pivot])]
    assert any(remainder)
    free = next(i for i, z in enumerate(remainder) if z and i not in basis)
    kernel = [Fraction(0)] * len(labels)
    kernel[free] = 1
    for pivot in sorted(basis, reverse=True):
        kernel[pivot] = -sum(basis[pivot][j] * kernel[j]
                             for j in range(pivot + 1, len(labels)))
    assert all(sum(row[j] * kernel[j] for j in range(len(labels))) == 0
               for row in basis.values())
    response = sum(Fraction(reverse_row[j]) * kernel[j] for j in range(len(labels)))
    assert response
    result = {
        "schema": "direct-splitting-p04-w320-allaux-gauge-selected-exact-v1",
        "passed": True,
        "source_irreps": ["form0", "form1", "form2", "form3", "hook1", "hook2", "hook3"],
        "raw_source_channels": len(labels),
        "labels": [[name, copy, order] for name, copy, order in labels],
        "source_scope": "Overcomplete raw Clifford-order envelope. This receipt does not independently prove every hook source family spans its B5 Hom space.",
        "gauge_tuples": [list(x) for x in gauge_tuples],
        "return_rows_per_tuple": len(weights),
        "checked_spatial_gauge_return_rows": checked,
        "row_sha256": digest.hexdigest(),
        "exact_rank_progression": progression,
        "exact_selected_gauge_rank": len(basis),
        "pivot_rows": pivot_rows,
        "reverse_row": [str(x) for x in reverse_row],
        "reverse_remainder_nonzero": [[i, str(z)] for i, z in enumerate(remainder) if z],
        "explicit_selected_gauge_kernel": [[i, str(z)] for i, z in enumerate(kernel) if z],
        "kernel_reverse_response": str(response),
        "mutation": "Setting the nonzero reverse remainder to zero would erase the selected gauge-kernel response and is detected by exact row reduction.",
        "consequence": "The selected 38,400 spatial old-A3 gauge-return equations from ten archived gauge-input tuples do not force the required form1 reverse row to vanish once sources from all seven auxiliary irreps are allowed. This is an exact selected-row non-obstruction, not a gauge-compatible solution.",
        "boundary": "The remaining 32-cubed gauge-input tuples, all charge/momentum reverse-cross equations, auxiliary-return gauge quotients, and A-A closure are untested. The earlier form1-only gauge separator cannot be promoted to the full ten-copy system.",
        "input_sha256": {str(p.relative_to(ROOT)): sha(p)
                         for p in (Path(__file__), source, LAYOUT, REVERSE,
                                   Path(gate.__file__))},
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"path": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "rows": checked, "rank": len(basis), "reverse": str(response)}))


if __name__ == "__main__":
    main()
