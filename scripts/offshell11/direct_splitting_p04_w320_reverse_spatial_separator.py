#!/usr/bin/env python3
"""Three-row spatial-A3 quotient separator for every W320 form1 return."""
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
import p04_aux_mixed_y_gauge_gate as gate
import p04_w320_form_multiblock_gauge as w320

BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
OUT = BASE / "w320_reverse_spatial_separator_v1.json"
LAYOUT = ROOT / "docs/11d-offshell-work/P00/legacy-layouts.json"
SOLUTION = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_solution.json"
INVENTORY = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031/new_fermion_rep_independent_audit.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    inventory = json.loads(INVENTORY.read_text())
    row = inventory["Hom_rows"]["form165"]
    assert row["constant_Hom"]["gamma_traceless_vector_spinor320"] == 1
    row = inventory["Hom_rows"]["form11"]
    assert row["momentum_linear_Hom"]["gamma_traceless_vector_spinor320"] == 2
    solution = json.loads(SOLUTION.read_text())
    assert solution["passed"]
    coefficients = [[Fraction(z) for z in x] for x in
                    next(x for x in solution["per_irrep"] if x["irrep"] == "form1")["coefficient_matrix"]]
    layout = json.loads(LAYOUT.read_text())["formats"]["QGAUGEP1"]
    source = ROOT / layout["path"]
    assert sha(source) == layout["sha256"]
    offset = next(a["offset"] for a in layout["arrays"] if a["name"] == "BF")

    # Every target triple is spatial at p=e0, hence lies in the fixed old-A3
    # quotient rather than the image of p wedge Lambda2.
    cells = [(0, 0, 1, 111), (0, 1, 1, 111), (0, 1, 23, 159)]
    rows = []
    with source.open("rb") as f, mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_READ) as raw:
        for alpha, axis, beta, boson in cells:
            def bf(u: int, spin: int) -> int:
                return struct.unpack_from("<i", raw,
                                          offset + 4 * ((beta * 231 + boson) * 352 + 32 * u + spin))[0]
            projected = []
            old_orders = []
            for order_index in range(6):
                y = w320.projected_source(1, order_index, (axis,), alpha)
                projected.append(sum(bf(u, spin) * y[u][spin]
                                     for u in range(11) for spin in range(32)))
                old_orders.append(sum(
                    bf(u, gate.y_word("form1", axis, gate.FORM_ORDERS[order_index], u)[alpha][0])
                    * gate.y_word("form1", axis, gate.FORM_ORDERS[order_index], u)[alpha][1]
                    for u in range(11)))
            old = [sum(coefficients[copy][q] * old_orders[q] for q in range(6))
                   for copy in (0, 1)]
            rows.append({"input": [alpha, axis, beta, boson],
                         "projected_six_raw_orders": [str(z) for z in projected],
                         "old_form1_copy0_and_copy1": [str(z) for z in old]})
    candidate = [[Fraction(z) for z in r["projected_six_raw_orders"]] for r in rows]
    old = [[Fraction(z) for z in r["old_form1_copy0_and_copy1"]] for r in rows]
    assert candidate == [
        [0, Fraction(6, 11), 0, Fraction(6, 11), 0, 0],
        [Fraction(10, 11), Fraction(-16, 11), Fraction(-10, 11), Fraction(-6, 11), 0, 0],
        [Fraction(-12, 11), Fraction(6, 11), Fraction(12, 11), Fraction(-6, 11), 0, 0],
    ]
    assert old == [[0, Fraction(81, 20)], [27, Fraction(-27, 5)],
                   [0, Fraction(-81, 10)]]
    dual = [Fraction(11, 5), Fraction(6, 5), Fraction(1)]
    assert all(sum(dual[i] * candidate[i][q] for i in range(3)) == 0
               for q in range(6))
    responses = [sum(dual[i] * old[i][copy] for i in range(3)) for copy in (0, 1)]
    assert responses == [Fraction(162, 5), Fraction(-567, 100)]
    minor = candidate[0][1] * candidate[1][0] - candidate[0][0] * candidate[1][1]
    assert minor == Fraction(60, 121)

    result = {
        "schema": "direct-splitting-p04-w320-reverse-spatial-separator-v1",
        "passed": True,
        "momentum": "e0",
        "old_A3_target": "three spatial triples (1,2,3) and (2,4,10), all outside K_A=p wedge Lambda2",
        "three_rows": rows,
        "target_dual": [str(z) for z in dual],
        "candidate_six_order_dual_responses": ["0"] * 6,
        "old_copy0_and_copy1_dual_responses": [str(z) for z in responses],
        "candidate_rank_two_minor": str(minor),
        "Hom_bounds": "B5 character gives one constant W320-to-A3 return and two momentum-linear form1-to-W320 sources. Six raw projected Clifford orders span the latter because their displayed rows have rank two.",
        "mutation": "Adding +1 to any third-row candidate entry changes its dual response from zero to +1.",
        "consequence": "For frozen old BF and archived auxiliary form1 Y, no combination of any number of W320 copies with arbitrary Lorentz-equivariant degree-one form1-to-W320 sources and constant W320-to-old-A3 returns can cancel either form1 copy's reverse cross on this spatial old-A3 quotient. The three-row dual annihilates the complete W320 correction class but not the old residual.",
        "boundary": "This is a fixed-old-law, fixed-auxiliary-Y, W320-only reverse-cross obstruction. A new S32 or W1408 fermion, modified old/auxiliary arrows, different gauge presentation or additional derivative order can evade it. It does not rule out an enlarged full supersymmetry module or establish irreducibility.",
        "input_sha256": {str(p.relative_to(ROOT)): sha(p)
                         for p in (Path(__file__), source, LAYOUT, SOLUTION, INVENTORY,
                                   Path(gate.__file__), Path(w320.__file__))},
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"path": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "dual_responses": [str(z) for z in responses]}))


if __name__ == "__main__":
    main()
