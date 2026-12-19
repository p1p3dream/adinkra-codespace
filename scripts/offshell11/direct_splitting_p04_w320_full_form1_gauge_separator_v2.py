#!/usr/bin/env python3
"""A spatial gauge-return row obstructs a form1-only W320 reverse repair."""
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
OUT = BASE / "w320_full_form1_gauge_separator_v2.json"
REVERSE = BASE / "w320_reverse_spatial_full_v2.json"
COEFFICIENTS = BASE / "w320_two_cross_normalization_v1.json"
LAYOUT = ROOT / "docs/11d-offshell-work/P00/legacy-layouts.json"
INVENTORY = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031/new_fermion_rep_independent_audit.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    assert json.loads(REVERSE.read_text())["passed"]
    assert json.loads(COEFFICIENTS.read_text())["passed"]
    inv = json.loads(INVENTORY.read_text())["Hom_rows"]
    assert inv["form165"]["constant_Hom"]["gamma_traceless_vector_spinor320"] == 1
    assert inv["form11"]["momentum_linear_Hom"]["gamma_traceless_vector_spinor320"] == 2
    form.RANK = 1
    form.TRIPLES = [(j,) for j in range(11)]
    gamma, charge = form.gamma_data()
    layout = json.loads(LAYOUT.read_text())["formats"]["QGAUGEP1"]
    source = ROOT / layout["path"]
    assert sha(source) == layout["sha256"]
    offset = next(a["offset"] for a in layout["arrays"] if a["name"] == "BF")

    # One row of the archived full ten-copy gauge image.  The displayed W
    # trial only receives a source from its form1 copy1 component.
    gauge_aux = [(j, z) for j, beta, z in form.source_coefficients(charge, gamma, 1, 0, 0)
                 if beta == 0]
    assert gauge_aux == [(10, 1)]
    return_charge = 2
    gauge_boson = 152  # old A3 spatial triple (2,3,9)
    reverse_boson = 175  # old A3 spatial triple (3,4,5)
    with source.open("rb") as f, mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_READ) as raw:
        def bf(beta: int, boson: int, u: int, spin: int) -> int:
            return struct.unpack_from("<i", raw,
                                      offset + 4 * ((beta * 231 + boson) * 352 + 32 * u + spin))[0]
        gauge = []
        reverse = []
        for order in range(6):
            gauge_w = [[sum(z * w320.projected_source(1, order, (j,), 0)[u][spin]
                            for j, z in gauge_aux)
                        for spin in range(32)] for u in range(11)]
            gauge.append(sum(bf(return_charge, gauge_boson, u, spin) * gauge_w[u][spin]
                             for u in range(11) for spin in range(32)))
            # The symmetric charge pair (0,0) has two equal orderings.
            reverse_w = w320.projected_source(1, order, (2,), 0)
            reverse.append(2 * sum(bf(0, reverse_boson, u, spin) * reverse_w[u][spin]
                                   for u in range(11) for spin in range(32)))
    assert gauge == [Fraction(12, 11), Fraction(-6, 11), Fraction(-12, 11),
                     Fraction(6, 11), 0, 0]
    assert reverse == [-2 * z for z in gauge]
    old_reverse = Fraction(-81, 5)
    assert json.loads(REVERSE.read_text())["first_nonzero_scaled_cell"] == [
        0, 0, 2, 175, [0, -78408, -24]]
    assert old_reverse == Fraction(-78408, 4840)
    assert gauge[0] != 0 and old_reverse != 0
    result = {
        "schema": "direct-splitting-p04-w320-full-form1-gauge-separator-v2",
        "passed": True,
        "momentum": "e0",
        "archived_full_tencopy_gauge_input": "Q_beta0 K_psi(e0) epsilon0; its form1 copy1 axis10 component is +1",
        "form1_to_W_source": "all six raw projected Clifford orders spanning the complete two-dimensional degree-one Hom(form1,W320)",
        "spatial_gauge_return_row": "BF_W charge2 to old A3 triple (2,3,9), boson152",
        "gauge_return_six_order_row": [str(z) for z in gauge],
        "symmetric_reverse_cross_row": "charges (0,0), form1 copy1 axis2 to old A3 triple (3,4,5), boson175",
        "reverse_six_order_row": [str(z) for z in reverse],
        "exact_relation": "reverse row = -2 times spatial gauge-return row on all six raw orders, hence on complete Hom(form1,W320)",
        "old_reverse_value": str(old_reverse),
        "mutation": "Adding +1 to the first reverse W320 row entry breaks its equality to -2 times the gauge row.",
        "consequence": "In a fixed-old-KA trial with one or more W320 copies, unique constant W320-to-A3 return and auxiliary-to-W sources restricted to form1, enforcing that W gauge images return only to old A3 gauge forces the W320 reverse contribution to vanish on this spatial row. But archived old BF Y is -81/5 there. The form1-only W320 repair is incompatible with this necessary gauge-return equation.",
        "boundary": "The archived full ten-copy auxiliary gauge input has nonzero components in other irreps. Allowing their auxiliary-to-W sources can cancel the selected gauge-return row without changing the form1 reverse input. Other new fermions, modified old/auxiliary arrows or gauge presentations can also evade. No full ten-copy no-go or irreducibility claim follows.",
        "input_sha256": {str(p.relative_to(ROOT)): sha(p)
                         for p in (Path(__file__), source, LAYOUT, INVENTORY,
                                   REVERSE, COEFFICIENTS, Path(form.__file__),
                                   Path(gate.__file__), Path(w320.__file__))},
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"path": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "old_reverse": str(old_reverse), "relation": "reverse=-2*gauge"}))


if __name__ == "__main__":
    main()
