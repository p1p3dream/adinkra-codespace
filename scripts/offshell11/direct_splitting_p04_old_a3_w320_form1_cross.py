#!/usr/bin/env python3
"""Exact bounded old-A3 to auxiliary-form1 cross comparison with W320 sources."""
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
import p04_new_fermion320_six_clebsch as clebsch

BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
OUT = BASE / "old_a3_w320_form1_cross_v1.json"
LEGACY = ROOT / "docs/11d-offshell-work/P00/legacy-layouts.json"
REMNANT = BASE / "old_a3_form1_cross_remnant_v1.json"
SIX = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031/new_fermion320_six_clebsch.json"


def sha(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def main() -> None:
    assert json.loads(REMNANT.read_text())["passed"]
    assert json.loads(SIX.read_text())["passed"]
    layout = json.loads(LEGACY.read_text())["formats"]["QGAUGEP1"]
    source = ROOT / layout["path"]
    assert sha(source) == layout["sha256"]
    offset = next(row["offset"] for row in layout["arrays"] if row["name"] == "six_FB")
    _, charge = form.gamma_data()
    inverse = [None] * 32
    for spin, (beta, sign) in enumerate(charge):
        inverse[beta] = (spin, sign)
    assert all(x is not None for x in inverse)

    count = 0
    nonzero = 0
    first = None
    ratios = [Fraction(-1, 6), Fraction(1, 6), Fraction(-1, 6)]
    mismatch = [0, 0, 0]
    pair0 = [[0] * 120 for _ in range(10)]
    triples = list(itertools.combinations(range(11), 3))
    with source.open("rb") as f, mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_READ) as raw:
        spatial_index = -1
        for triple_index, triple in enumerate(triples):
            if triple[0] == 0:
                continue
            spatial_index += 1
            boson = 66 + triple_index
            maps = [[clebsch.projected_vector("threeform", k, triple, 0, spin)
                     for k in range(3)] for spin in range(32)]
            for alpha in range(32):
                spin_alpha, sign_alpha = inverse[alpha]
                for beta in range(alpha, 32):
                    spin_beta, sign_beta = inverse[beta]
                    for u in range(1, 11):
                        i1 = (beta * 352 + 32 * u + spin_alpha) * 231 + boson
                        i2 = (alpha * 352 + 32 * u + spin_beta) * 231 + boson
                        old = form.ETA[u] * (
                            sign_alpha * struct.unpack_from("<i", raw, offset + 4 * i1)[0]
                            + sign_beta * struct.unpack_from("<i", raw, offset + 4 * i2)[0]
                        )
                        new = [form.ETA[u] * (
                            sign_alpha * maps[beta][k][32 * u + spin_alpha]
                            + sign_beta * maps[alpha][k][32 * u + spin_beta]
                        ) for k in range(3)]
                        count += 1
                        nonzero += old != 0
                        if alpha == beta == 0:
                            pair0[u - 1][spatial_index] = old
                        if first is None and old:
                            first = [alpha, beta, u, boson, list(triple), old, new]
                        for k in range(3):
                            mismatch[k] += old != ratios[k] * new[k]
        assert spatial_index == 119
    assert count == 528 * 10 * 120 and mismatch == [0, 0, 0]
    assert first is not None
    assert pair0[4][36] == -2  # the first old boson witness

    # A single changed raw old cell breaks the corresponding ratio.  This is
    # a numerical control, not a mutation of the archived binary.
    mutation = {
        "first_cell": first[:5],
        "old_before": first[5],
        "old_after_plus_one": first[5] + 1,
        "ratio0_rhs": str(ratios[0] * first[6][0]),
    }
    assert Fraction(first[5] + 1) != ratios[0] * first[6][0]
    result = {
        "schema": "direct-splitting-p04-old-a3-w320-form1-cross-v1",
        "passed": True,
        "checked_cells": count,
        "nonzero_old_cells": nonzero,
        "mismatches": mismatch,
        "ratios_old_sixFB_to_11P320_sources": [str(x) for x in ratios],
        "first_nonzero": first,
        "mutation": mutation,
        "normalization": "Old entries are the archived six_FB integer numerator and new entries use 11 P320 of each of the three complete A3-to-W320 degree-one Clebsch maps. The same form1 X0 charge-dual/eta pairing is applied to both.",
        "consequence": "The rank-eight equal-charge old A3-to-form1 X0 cross remnant is reproduced, up to a nonzero rational coefficient, by every one of the three independent W320 A3 source maps on all 633600 tested e0 transverse cells. It is not a source-level obstruction in this bounded cross block.",
        "boundary": "Only the e0, form1-copy0 transverse cross projection is checked. Gauge descent, return cross blocks, all auxiliary copies, auxiliary-auxiliary closure and all-charge full supersymmetry remain open. The three Clebsch maps may differ on those other blocks.",
        "input_sha256": {str(p.relative_to(ROOT)): sha(p)
                         for p in (Path(__file__), source, LEGACY, REMNANT, SIX,
                                   Path(clebsch.__file__), Path(form.__file__))},
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"path": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "checked_cells": count, "nonzero": nonzero}))


if __name__ == "__main__":
    main()
