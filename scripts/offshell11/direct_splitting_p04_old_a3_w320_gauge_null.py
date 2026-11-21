#!/usr/bin/env python3
"""A gauge-inert A3-to-W320 source that reaches the old form1 cross block."""
from __future__ import annotations

import hashlib
import itertools
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import p04_new_fermion320_six_clebsch as clebsch

BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
OUT = BASE / "old_a3_w320_gauge_null_v1.json"
CROSS = BASE / "old_a3_w320_form1_cross_v1.json"
SIX = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031/new_fermion320_six_clebsch.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    cross = json.loads(CROSS.read_text())
    assert cross["passed"] and json.loads(SIX.read_text())["passed"]
    triples = [t for t in itertools.combinations(range(11), 3) if t[0] == 0]
    assert len(triples) == 45
    cells = 0
    active_rows = 0
    first_two = []
    for triple in triples:
        for spin in range(32):
            maps = [clebsch.projected_vector("threeform", k, triple, 0, spin)
                    for k in range(3)]
            for coordinate in range(352):
                row = [m[coordinate] for m in maps]
                cells += 1
                assert row[0] + 3 * row[2] == 0
                if any(row):
                    active_rows += 1
                    if triple == (0, 1, 2) and spin == 0 and coordinate in (14, 46):
                        first_two.append([list(triple), spin, coordinate, row])
    assert cells == 45 * 32 * 352 and active_rows == 15840
    assert first_two == [
        [[0, 1, 2], 0, 14, [-60, -16, 20]],
        [[0, 1, 2], 0, 46, [6, -16, -2]],
    ]
    minor = first_two[0][3][0] * first_two[1][3][1] - first_two[0][3][1] * first_two[1][3][0]
    assert minor == 1056
    old_to_new = cross["ratios_old_sixFB_to_11P320_sources"]
    assert old_to_new == ["-1/6", "1/6", "-1/6"]
    result = {
        "schema": "direct-splitting-p04-old-a3-w320-gauge-null-v1",
        "passed": True,
        "momentum": "p=e0",
        "old_A3_gauge_domain": "span of the 45 triples containing e0, namely p wedge Lambda2",
        "checked_source_cells": cells,
        "active_three_map_rows": active_rows,
        "gauge_restriction_rank": 2,
        "gauge_restriction_kernel": [1, 0, 3],
        "gauge_kernel_proof": "Every 352-coordinate source row satisfies U0+3U2=0; the displayed two-row minor 1056 proves rank at least two, hence exactly two and a unique one-dimensional kernel.",
        "two_row_witness": first_two,
        "cross_old_sixFB_to_11P320_gauge_null_ratio": "-1/24",
        "cross_ratio_proof": "The form1-X0 cross ratios for U0,U1,U2 are (-1,+1,-1)/6 on all 633600 cells. For U0+3U2 the ratio is -1/24. The cross is nonzero on 14336 cells.",
        "covariance_extension": "Each U map is Lorentz-equivariant by the complete six-Clebsch receipt. The old p wedge Lambda2 gauge map is equivariant. Vanishing at e0 for all Lambda2 and charge spinors therefore holds on the open timelike momentum orbit, then at all momenta as a polynomial identity.",
        "mutation": "Changing the U2 value at source ((0,1,2), spin0, coordinate14) by +1 changes U0+3U2 from zero to +3.",
        "consequence": "The A3-to-W320 source U0+3U2 is nonzero on the old spatial A3 quotient and annihilates the old A3 gauge image, while reproducing the restricted old A3-to-form1 X0 cross block up to a rational coefficient.",
        "boundary": "This proves an exact source-level gauge-factorization and one restricted cross-block match, not a full supersymmetry correction. Its return arrow, other auxiliary X copies, enlarged gauge graph, A-A closure and all-charge laws are open.",
        "input_sha256": {str(p.relative_to(ROOT)): sha(p)
                         for p in (Path(__file__), CROSS, SIX, Path(clebsch.__file__))},
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"path": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "source_cells": cells, "rank": 2, "minor": minor}))


if __name__ == "__main__":
    main()
