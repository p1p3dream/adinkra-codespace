#!/usr/bin/env python3
"""Bounded reverse old-A3/form1 cross for the inherited W320 return ansatz."""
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
import p04_aux_form_degree01_screen as form
from p04_new_fermion320_cross_slice import p32

BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
OUT = BASE / "old_a3_w320_reverse_slice_v1.json"
SOLUTION = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_solution.json"
LAYOUT = ROOT / "docs/11d-offshell-work/P00/legacy-layouts.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    layout = json.loads(LAYOUT.read_text())["formats"]["QGAUGEP1"]
    source = ROOT / layout["path"]
    assert sha(source) == layout["sha256"]
    offset = next(row["offset"] for row in layout["arrays"] if row["name"] == "BF")
    solution = json.loads(SOLUTION.read_text())
    assert solution["passed"]
    coefficient = [[Fraction(z) for z in row] for row in
                   next(x for x in solution["per_irrep"] if x["irrep"] == "form1")["coefficient_matrix"]]
    form.RANK = 1
    form.TRIPLES = [(j,) for j in range(11)]
    gamma, _ = form.gamma_data()
    triples = list(itertools.combinations(range(11), 3))
    rows = []
    with source.open("rb") as f, mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_READ) as raw:
        for copy in (0, 1):
            for j in range(11):
                y = [[sum(coefficient[copy][i] * form.y_entry(gamma, order, (j,), 0, u, 0, s)
                          for i, order in enumerate(form.ORDERS))
                      for s in range(32)] for u in range(11)]
                tracepart = p32(y, gamma)
                projected = [[y[u][s] - tracepart[u][s] for s in range(32)]
                             for u in range(11)]
                for triple_index, triple in enumerate(triples):
                    if triple[0] == 0:
                        continue
                    boson = 66 + triple_index
                    old = Fraction(0)
                    new = Fraction(0)
                    for u in range(11):
                        for s in range(32):
                            cell = (boson * 352 + 32 * u + s)
                            z = struct.unpack_from("<i", raw, offset + 4 * cell)[0]
                            if z:
                                old += z * y[u][s]
                                new += z * projected[u][s]
                    rows.append((copy, j, boson, list(triple), old, new))
    assert len(rows) == 2 * 11 * 120
    first_old_zero_new = next(row for row in rows if row[4] == 0 and row[5])
    first_old_nonzero = next(row for row in rows if row[4])
    determinant = first_old_zero_new[4] * first_old_nonzero[5] - first_old_zero_new[5] * first_old_nonzero[4]
    assert determinant
    counts = {
        "old_nonzero": sum(row[4] != 0 for row in rows),
        "projected_nonzero": sum(row[5] != 0 for row in rows),
        "old_zero_projected_nonzero": sum(row[4] == 0 and row[5] != 0 for row in rows),
    }
    result = {
        "schema": "direct-splitting-p04-old-a3-w320-reverse-slice-v1",
        "passed": True,
        "momentum": "e0",
        "charges": [0, 0],
        "inputs": "both auxiliary form1 copies, all 11 axes, charge0",
        "outputs": "120 spatial old A3 quotient triples, BF charge0",
        "checked_cells": len(rows),
        "counts": counts,
        "first_old_zero_projected_nonzero": [str(x) for x in first_old_zero_new],
        "first_old_nonzero": [str(x) for x in first_old_nonzero],
        "two_row_minor": str(determinant),
        "mutation": "Adding +1 to the first old-zero row's projected value changes the displayed two-row minor by minus the nonzero old value in the second row.",
        "consequence": "For the inherited return ansatz BF restricted to W320 and Y projected to W320, no single scalar coefficient makes the reverse old-A3/form1 cross proportional to the archived old BF Y block even on this one-charge slice. The first form1 copy has old=0 but projected return nonzero.",
        "boundary": "This only tests the inherited BF/P320/Y return ansatz on one charge pair. Other W320-to-A3 Clebsch maps, W32 or W1408 channels, changes to Y and gauge quotient may cancel the displayed residual. No full reverse-cross obstruction is claimed.",
        "input_sha256": {str(p.relative_to(ROOT)): sha(p)
                         for p in (Path(__file__), source, LAYOUT, SOLUTION,
                                   Path(form.__file__))},
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"path": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "counts": counts, "minor": str(determinant)}))


if __name__ == "__main__":
    main()
