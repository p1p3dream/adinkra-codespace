#!/usr/bin/env python3
"""Complete symmetric-charge form1-to-old-A3 spatial reverse block with W320."""
from __future__ import annotations

import hashlib
import itertools
import json
import math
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
OUT = BASE / "w320_reverse_spatial_full_v2.json"
INVALIDATION = BASE / "w320_reverse_spatial_separator_v1_invalidation.json"
LAYOUT = ROOT / "docs/11d-offshell-work/P00/legacy-layouts.json"
SOLUTION = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_solution.json"


def sha(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def main() -> None:
    assert json.loads(INVALIDATION.read_text())["passed"]
    solution = json.loads(SOLUTION.read_text())
    assert solution["passed"]
    coefficients = [[Fraction(z) for z in row] for row in
                    next(x for x in solution["per_irrep"] if x["irrep"] == "form1")["coefficient_matrix"]]
    scale = math.lcm(*(z.denominator for row in coefficients for z in row))
    assert scale == 4840
    layout = json.loads(LAYOUT.read_text())["formats"]["QGAUGEP1"]
    source = ROOT / layout["path"]
    assert sha(source) == layout["sha256"]
    offset = next(a["offset"] for a in layout["arrays"] if a["name"] == "BF")

    # Integer arrays for complete old Y copy0/copy1 and 11 P320 of one
    # explicitly chosen auxiliary-form1-to-W320 source.  The /4840 and /11
    # factors are applied only in the exact final comparison.
    vectors = [[[[0] * 352 for _ in range(11)] for _ in range(32)] for _ in range(3)]
    for alpha in range(32):
        for axis in range(11):
            projected = w320.projected_source(1, 0, (axis,), alpha)
            for u in range(11):
                for spin in range(32):
                    z = 11 * projected[u][spin]
                    assert z.denominator == 1
                    vectors[2][alpha][axis][32 * u + spin] = int(z)
            for order_index in range(6):
                for u in range(11):
                    spin, sign = gate.y_word("form1", axis,
                                             gate.FORM_ORDERS[order_index], u)[alpha]
                    for copy in (0, 1):
                        z = scale * coefficients[copy][order_index]
                        assert z.denominator == 1
                        vectors[copy][alpha][axis][32 * u + spin] += int(z) * sign

    triples = list(itertools.combinations(range(11), 3))
    spatial = [66 + index for index, triple in enumerate(triples) if triple[0] > 0]
    assert len(spatial) == 120
    bf = {}
    with source.open("rb") as f, mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_READ) as raw:
        for beta in range(32):
            for boson in spatial:
                start = (beta * 231 + boson) * 352
                bf[beta, boson] = [
                    (i, z) for i in range(352)
                    if (z := struct.unpack_from("<i", raw, offset + 4 * (start + i))[0])
                ]
    bf_nonzero = sum(len(row) for row in bf.values())
    assert bf_nonzero == 11520

    cells = 0
    counts = [0, 0, 0]
    mismatches = [0, 0]
    first = None
    for alpha in range(32):
        for beta in range(alpha, 32):
            for axis in range(11):
                left = [vectors[k][alpha][axis] for k in range(3)]
                right = [vectors[k][beta][axis] for k in range(3)]
                for boson in spatial:
                    sums = [sum(z * left[k][i] for i, z in bf[beta, boson])
                            + sum(z * right[k][i] for i, z in bf[alpha, boson])
                            for k in range(3)]
                    cells += 1
                    counts = [counts[k] + (sums[k] != 0) for k in range(3)]
                    # BF Y_form1 copy0 = 0.  BF Y_form1 copy1 is a fixed
                    # multiple of BF P320 M0 on the spatial A3 quotient.
                    mismatches[0] += sums[0] != 0
                    mismatches[1] += Fraction(sums[1], scale) != Fraction(297, 40) * Fraction(sums[2], 11)
                    if first is None and sums[1]:
                        first = [alpha, beta, axis, boson, sums]
    assert cells == 528 * 11 * 120 and counts == [0, 14336, 14336]
    assert mismatches == [0, 0] and first is not None
    result = {
        "schema": "direct-splitting-p04-w320-reverse-spatial-full-v2",
        "passed": True,
        "momentum": "e0",
        "target": "all 120 spatial old-A3 quotient triples, both auxiliary form1 copies, all 528 unordered charge pairs and 11 form1 axes",
        "symmetric_two_orderings": "BF_beta Y_alpha plus BF_alpha Y_beta, including alpha=beta doubled",
        "checked_cells_per_copy": cells,
        "BF_nonzero_cells_on_all_spatial_A3_rows": bf_nonzero,
        "nonzero_cells_old_copy0_old_copy1_W320_source": counts,
        "mismatches": mismatches,
        "source_map": "P320 of raw Clifford order (A,p,u) from the six form1-to-W320 order family",
        "exact_copy0_identity": "BF_old Y_form1_copy0 = 0 on the spatial old-A3 quotient",
        "exact_copy1_identity": "BF_old Y_form1_copy1 = (297/40) BF_old P320 M0 on the spatial old-A3 quotient",
        "normalization": "Archived form1 Y coefficients have common denominator 4840; P320 map is accumulated as 11 P320. Exact rational divisors are restored before equality.",
        "first_nonzero_scaled_cell": first,
        "mutation": "Increasing one old copy1 target cell by +1 after the 4840 scaling breaks its exact ratio to the W320 column.",
        "supersedes": "The one-order W320 spatial separator v1 was invalid because it omitted the second charge ordering; see the immutable invalidation sidecar.",
        "consequence": "The entire symmetrized form1-to-spatial-old-A3 reverse cross is reachable by one explicit W320 auxiliary source at p=e0. This is a quotient-projected reverse-block identity, not a gauge-compatible or full old-A3 closure solution.",
        "boundary": "Time-containing old A3 outputs, other auxiliary copies, new-W320 gauge descent, full momentum polynomial, auxiliary-auxiliary closure and other new fermion irreps remain open.",
        "input_sha256": {str(p.relative_to(ROOT)): sha(p)
                         for p in (Path(__file__), source, LAYOUT, SOLUTION,
                                   INVALIDATION, Path(gate.__file__), Path(w320.__file__))},
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"path": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "cells_per_copy": cells, "nonzero": counts}))


if __name__ == "__main__":
    main()
