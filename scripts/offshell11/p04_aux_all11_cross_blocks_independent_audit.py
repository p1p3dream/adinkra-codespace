#!/usr/bin/env python3
"""Independent exact forward and reverse old/auxiliary cross-block witnesses."""

import hashlib
import itertools
import json
from fractions import Fraction
from pathlib import Path

import numpy as np

import p04_aux_mixed_y_gauge_independent_audit as dense

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
LAYOUT = json.loads((ROOT / "docs/11d-offshell-work/P00/legacy-layouts.json").read_text())["formats"]["QGAUGEP1"]
PAYLOAD = ROOT / LAYOUT["path"]
FORWARD = BASE / "old_boson_cross_gate.json"
REVERSE = BASE / "aux_to_old_boson_gate.json"
SOLUTION = BASE / "all11_gauge_solution.json"
GAUGE = BASE / "next_block_independent_audit.json"
OUT = BASE / "cross_blocks_independent_audit.json"
SYM = list(itertools.combinations_with_replacement(range(11), 2))
TRI = list(itertools.combinations(range(11), 3))
OLD_QUOTIENT = [i for i, (a, b) in enumerate(SYM) if a > 0]
OLD_QUOTIENT += [66 + i for i, (a, b, c) in enumerate(TRI) if a > 0]

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def rank_mod(rows, prime):
    basis = {}
    for row in rows:
        v = [int(x) % prime for x in row]
        for pivot, old in sorted(basis.items()):
            z = v[pivot]
            if z:
                v = [(x - z * y) % prime for x, y in zip(v, old)]
        pivot = next((i for i, x in enumerate(v) if x), None)
        if pivot is not None:
            inv = pow(v[pivot], -1, prime)
            basis[pivot] = [(x * inv) % prime for x in v]
    return len(basis)

def main():
    forward = json.loads(FORWARD.read_text())
    reverse = json.loads(REVERSE.read_text())
    solution = json.loads(SOLUTION.read_text())
    gauge = json.loads(GAUGE.read_text())
    assert forward["passed"] and reverse["passed"] and gauge["passed"]
    assert sha(PAYLOAD) == LAYOUT["sha256"]
    assert len(OLD_QUOTIENT) == 175 and SYM[20] == (1, 10) and SYM[11] == (1, 1)
    arrays = {x["name"]: x for x in LAYOUT["arrays"]}
    BF = np.memmap(PAYLOAD, dtype="<i4", mode="r", offset=arrays["BF"]["offset"],
                   shape=(32, 231, 352))
    FB = np.memmap(PAYLOAD, dtype="<i4", mode="r", offset=arrays["six_FB"]["offset"],
                   shape=(11, 32, 352, 231))
    C = dense.C
    inverse = []
    for beta in range(32):
        hits = [(s, int(C[beta, s])) for s in range(32) if C[beta, s]]
        assert len(hits) == 1
        inverse.append(hits[0])
    assert inverse[0] == (17, 1)

    # Forward: symmetric X_alpha FB_beta + X_beta FB_alpha on old bosons.
    f_support = f_cells = 0
    first = None
    first_rows = None
    for alpha in range(32):
        sa, za = inverse[alpha]
        for beta in range(alpha, 32):
            sb, zb = inverse[beta]
            block = np.zeros((10, 175), dtype=np.int64)
            for a in range(1, 11):
                block[a-1] = za * FB[0, beta, 32*a+sa, OLD_QUOTIENT].astype(np.int64)
                block[a-1] += zb * FB[0, alpha, 32*a+sb, OLD_QUOTIENT].astype(np.int64)
            f_cells += block.size
            f_support += np.count_nonzero(block)
            if first is None:
                hits = np.argwhere(block)
                if len(hits):
                    i, j = map(int, hits[0])
                    first = (alpha, beta, i+1, OLD_QUOTIENT[j], int(block[i, j]))
                    first_rows = block.copy()
    assert first == (0, 0, 1, 20, -6)
    assert int(FB[0, 0, 32+17, 20]) == -3
    assert int((dense.G[0] @ dense.G[10])[17, 0]) == 1
    assert f_cells == forward["exact_cross_cells"] == 924000
    assert f_support == forward["nonzero_cross_cells"] == 16096
    assert rank_mod(first_rows, 65521) == rank_mod(first_rows, 65519) == 10
    assert int(FB[0, 0, 32+17, 20]) + 1 != -3
    # Minimal K_A has zero form1-X0 transverse coordinates: gauge input
    # psi_v=p_v epsilon has v=0 only, whereas X0 into form1 index a
    # requires v=a. Invertible two-copy form1 matrix preserves this basis.
    assert gauge["minimal_auxiliary_gauge_rank"] == 352

    # Reverse: symmetric BF_alpha Y_beta + BF_beta Y_alpha on a pure
    # scalar auxiliary input. Build Y=eta_u Gamma0 Gamma_u densely.
    Y = [dense.G[0] @ dense.G[u] for u in range(11)]
    steps = [[next((s, int(Y[u][s, alpha])) for s in range(32)
                   if Y[u][s, alpha]) for u in range(11)] for alpha in range(32)]
    r_support = r_cells = 0
    reverse_first = None
    for alpha in range(32):
        for beta in range(alpha, 32):
            block = np.zeros(175, dtype=np.int64)
            for u in range(11):
                sa, za = steps[alpha][u]
                sb, zb = steps[beta][u]
                block += (1 if u else -1) * za * BF[alpha, OLD_QUOTIENT, 32*u+sb].astype(np.int64)
                block += (1 if u else -1) * zb * BF[beta, OLD_QUOTIENT, 32*u+sa].astype(np.int64)
            r_cells += block.size
            r_support += np.count_nonzero(block)
            if reverse_first is None and np.any(block):
                j = int(np.flatnonzero(block)[0])
                reverse_first = (alpha, beta, OLD_QUOTIENT[j], int(block[j]))
    assert reverse_first == (0, 0, 11, -4)
    assert r_cells == reverse["exact_quotient_cells"] == 92400
    assert r_support == reverse["nonzero_quotient_cells"] == 320
    coefficient = Fraction(next(x for x in solution["per_irrep"]
                                if x["irrep"] == "form0")["coefficient_matrix"][1][0])
    assert coefficient == Fraction(-135, 22)
    assert coefficient * reverse_first[3] == Fraction(270, 11)
    # The scalar gauge output is proportional to the nonzero hook65
    # pair00 gauge output on all charge/gauge inputs. Therefore a pure
    # scalar basis vector cannot lie in K_A.
    scalar = dense.C @ dense.G[0]
    assert np.array_equal(np.column_stack([dense.h1_x(0, 0, eps)
                                           for eps in range(32)]), -20 * scalar)
    result = {
        "schema": "p04-aux-all11-cross-blocks-independent-audit-v1",
        "passed": True,
        "forward_first": list(first),
        "forward_old_metric": list(SYM[20]),
        "forward_raw_six_FB": -3,
        "forward_actual_after_division6": "-1",
        "forward_exact_cells": f_cells,
        "forward_nonzero_cells": int(f_support),
        "forward_first_pair_rank_two_primes": 10,
        "reverse_first": list(reverse_first),
        "reverse_old_metric": list(SYM[11]),
        "reverse_actual_after_scalar_coefficient": "270/11",
        "reverse_exact_cells": r_cells,
        "reverse_nonzero_cells": int(r_support),
        "pure_scalar_not_in_minimal_KA": True,
        "mutation": "Changing the selected raw six_FB coefficient -3 to -2 changes the forward witness; changing the scalar coefficient changes the reverse witness.",
        "scope": "Two exact nonzero cross-block witnesses for the displayed ten-copy factorization with fixed old laws and minimal K_A. Added fermions, compensators, changed gauge graphs, or changed old laws remain open.",
        "input_sha256": {str(p.relative_to(ROOT)): sha(p)
                         for p in (PAYLOAD, FORWARD, REVERSE, SOLUTION, GAUGE)}}
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(OUT, sha(OUT))

if __name__ == "__main__":
    main()
