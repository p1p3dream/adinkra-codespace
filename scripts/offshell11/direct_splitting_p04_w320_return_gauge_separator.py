#!/usr/bin/env python3
"""One exact gauge row separates every gauge-inert W320 return repair."""
from __future__ import annotations

import hashlib
import json
import mmap
import struct
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import p04_aux_form_degree01_screen as form
import p04_aux_mixed_y_gauge_gate as gate
import p04_w320_form_multiblock_gauge as w320

BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
OUT = BASE / "w320_return_gauge_separator_v1.json"
LAYOUT = ROOT / "docs/11d-offshell-work/P00/legacy-layouts.json"
SOLUTION = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_solution.json"
INVENTORY = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031/new_fermion_rep_independent_audit.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    inventory = json.loads(INVENTORY.read_text())
    assert inventory["Hom_rows"]["form165"]["constant_Hom"]["gamma_traceless_vector_spinor320"] == 1
    assert inventory["Hom_rows"]["form11"]["momentum_linear_Hom"]["gamma_traceless_vector_spinor320"] == 2
    solution = json.loads(SOLUTION.read_text())
    assert solution["passed"]
    form.RANK = 1
    form.TRIPLES = [(j,) for j in range(11)]
    gamma, charge = form.gamma_data()

    # Gauge source: Q_beta=0 on K_psi(e0) epsilon_0.  Only the second
    # auxiliary form1 copy has a component in the selected W output row.
    gauge_axes = [(j, z) for j, beta, z in form.source_coefficients(charge, gamma, 1, 0, 0)
                  if beta == 0]
    assert gauge_axes == [(10, 1)]
    gauge = [sum(z * w320.projected_source(1, q, (j,), 0)[1][0]
                 for j, z in gauge_axes) for q in range(6)]

    # Return row: auxiliary form1 copy1, axis j=2, charge0, then the unique
    # constant W320-to-old-A3 return represented by BF_old restricted to W320.
    layout = json.loads(LAYOUT.read_text())["formats"]["QGAUGEP1"]
    source = ROOT / layout["path"]
    assert sha(source) == layout["sha256"]
    offset = next(a["offset"] for a in layout["arrays"] if a["name"] == "BF")
    boson = 175  # old spatial A3 triple (3,4,5)
    return_row = []
    old_raw_orders = []
    with source.open("rb") as f, mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_READ) as raw:
        def bf(u: int, spin: int) -> int:
            return struct.unpack_from("<i", raw, offset + 4 * (boson * 352 + 32 * u + spin))[0]
        for q in range(6):
            projected = w320.projected_source(1, q, (2,), 0)
            return_row.append(sum(bf(u, spin) * projected[u][spin]
                                  for u in range(11) for spin in range(32)))
            old_raw_orders.append(sum(bf(u, gate.y_word("form1", 2, gate.FORM_ORDERS[q], u)[0][0])
                                      * gate.y_word("form1", 2, gate.FORM_ORDERS[q], u)[0][1]
                                      for u in range(11)))
    coefficient = [Fraction(z) for z in next(x for x in solution["per_irrep"]
                                              if x["irrep"] == "form1")["coefficient_matrix"][1]]
    old = sum(coefficient[q] * old_raw_orders[q] for q in range(6))
    assert gauge == [Fraction(-4, 11), Fraction(2, 11), Fraction(4, 11), Fraction(-2, 11), 0, 0]
    assert return_row == [3 * z for z in gauge]
    assert old == Fraction(-81, 10)
    assert return_row[0] != 0

    result = {
        "schema": "direct-splitting-p04-w320-return-gauge-separator-v1",
        "passed": True,
        "momentum": "e0",
        "gauge_input": "K_psi(e0) epsilon0 acted on by charge beta0; selected auxiliary form1 copy1 gauge component is axis10 with coefficient +1",
        "gauge_output": "new W320 source charge alpha0, vector1, spinor0",
        "gauge_row_six_raw_orders": [str(z) for z in gauge],
        "reverse_input": "auxiliary form1 copy1, axis2, charge alpha0",
        "reverse_output": "old A3 spatial triple (3,4,5), boson175, charge beta0",
        "reverse_w320_row_six_raw_orders": [str(z) for z in return_row],
        "exact_identity": "reverse W320 row = 3 x gauge row for all six raw Clifford orders, hence for their complete two-dimensional projected Hom span",
        "old_reverse_value": str(old),
        "constant_return_Hom_dimension": 1,
        "momentum_linear_form1_to_W320_Hom_dimension": 2,
        "mutation": "Changing the first reverse W320 row entry by +1 breaks its equality to three times the gauge row.",
        "consequence": "If the added W320 has no gauge image and its auxiliary-to-W320 source is restricted to the two form1 copies, with frozen old BF/Y and auxiliary gauge map, the selected gauge equation forces the W320 reverse row to zero while the old reverse row is -81/10. Thus this gauge-inert, form1-source-only W320 trial cannot repair the reverse cross, even though U0+3U2 repairs the forward restricted cross.",
        "boundary": "Sources from the other eight auxiliary irreps can cancel the selected gauge response. A nonzero W320 gauge image, changed old/auxiliary arrows, other new fermion irreps, additional copies or a broader gauge presentation may also evade this one-row obstruction. This is not a full no-go or irreducibility theorem.",
        "input_sha256": {str(p.relative_to(ROOT)): sha(p)
                         for p in (Path(__file__), source, LAYOUT, SOLUTION, INVENTORY,
                                   Path(form.__file__), Path(gate.__file__), Path(w320.__file__))},
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"path": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "old": str(old), "row_identity": True}))


if __name__ == "__main__":
    main()
