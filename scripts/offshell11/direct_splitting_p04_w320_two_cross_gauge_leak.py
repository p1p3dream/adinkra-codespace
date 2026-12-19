#!/usr/bin/env python3
"""One fixed-gauge quotient leak for the normalized one-W320 two-cross trial."""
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
import p04_w320_form_multiblock_gauge as w320

BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
OUT = BASE / "w320_two_cross_gauge_leak_v1.json"
COEFFICIENTS = BASE / "w320_two_cross_normalization_v1.json"
LAYOUT = ROOT / "docs/11d-offshell-work/P00/legacy-layouts.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    trial = json.loads(COEFFICIENTS.read_text())
    assert trial["passed"]
    c = Fraction(trial["one_exact_coefficient_choice"]["aux_form1_copy1_to_W_P320_M0"])
    d = Fraction(trial["one_exact_coefficient_choice"]["W_to_old_A3_BF_restricted"])
    assert (c, d) == (1, Fraction(-297, 40))
    form.RANK = 1
    form.TRIPLES = [(j,) for j in range(11)]
    gamma, charge = form.gamma_data()
    gauge_aux = [(j, z) for j, beta, z in form.source_coefficients(charge, gamma, 1, 0, 0)
                 if beta == 0]
    assert gauge_aux == [(10, 1)]
    gauge_w = [[sum(z * w320.projected_source(1, 0, (j,), 0)[u][spin]
                    for j, z in gauge_aux)
                for spin in range(32)] for u in range(11)]
    layout = json.loads(LAYOUT.read_text())["formats"]["QGAUGEP1"]
    source = ROOT / layout["path"]
    assert sha(source) == layout["sha256"]
    offset = next(a["offset"] for a in layout["arrays"] if a["name"] == "BF")
    boson = 153  # spatial old-A3 triple (2,3,10)
    return_charge = 1
    with source.open("rb") as f, mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_READ) as raw:
        raw_return = sum(
            struct.unpack_from("<i", raw,
                               offset + 4 * ((return_charge * 231 + boson) * 352 + 32 * u + spin))[0]
            * gauge_w[u][spin]
            for u in range(11) for spin in range(32))
    assert raw_return == Fraction(10, 11)
    actual = c * d * raw_return
    assert actual == Fraction(-27, 4)
    # The old A3 gauge map is p wedge Lambda2, supported on triples with e0.
    assert 0 not in (2, 3, 10)
    result = {
        "schema": "direct-splitting-p04-w320-two-cross-gauge-leak-v1",
        "passed": True,
        "momentum": "e0",
        "old_gauge_seed": "K_psi(e0) epsilon0",
        "auxiliary_gauge_step": "Q_beta0 produces form1 copy1 axis10 coefficient +1",
        "new_W_step": "charge alpha0, projected M0 source; no other auxiliary-to-W sources in the displayed coefficient choice",
        "return_step": "BF_W charge delta1 to old A3 spatial triple (2,3,10), boson153",
        "raw_return": str(raw_return),
        "coefficient_product": str(c * d),
        "spatial_quotient_value": str(actual),
        "old_KA_same_coordinate": "0 because p wedge Lambda2 has a time leg at e0",
        "mutation": "Deleting the BF return coefficient at this nonzero cell changes the quotient value by a nonzero rational amount.",
        "consequence": "The displayed one-W320 two-cross coefficient choice is not a compatible fixed-gauge lift: its auxiliary gauge image returns to a physical spatial old-A3 coordinate.",
        "boundary": "Other auxiliary-to-W sources, a nonzero W gauge image jointly involving other fermions, changed old gauge presentation or modified arrows can cancel this one cell. It is not a no-go for all W320 extensions or full irreducibility.",
        "input_sha256": {str(p.relative_to(ROOT)): sha(p)
                         for p in (Path(__file__), COEFFICIENTS, LAYOUT,
                                   source, Path(form.__file__), Path(w320.__file__))},
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"path": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "spatial_quotient_value": str(actual)}))


if __name__ == "__main__":
    main()
