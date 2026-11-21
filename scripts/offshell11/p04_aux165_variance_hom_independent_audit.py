#!/usr/bin/env python3
"""Independent exact typing and Hom audit for the degree-(0,1) 165 family."""

import hashlib
import json
from itertools import combinations
from pathlib import Path

import count_p04_invariant_channels as chars
import p04_aux165_variance_canary as canary
from certify_charge_channel_basis import product
from p04_aux165_composition_screen import ETA, TRIPLES, gamma_data, source_coefficients

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux165_composition_20261031"
OUT = BASE / "variance_hom_independent_audit.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def entry(matrix, row, col):
    target, sign = matrix[col]
    return sign if target == row else 0


def main():
    gamma, charge = gamma_data()
    identity = [(i, 1) for i in range(32)]
    clifford = 0
    for a in range(11):
        for b in range(a, 11):
            xy, yx = product(gamma[a], gamma[b]), product(gamma[b], gamma[a])
            for col in range(32):
                for row in range(32):
                    assert entry(xy, row, col) + entry(yx, row, col) == (2 * ETA[a] if a == b and row == col else 0)
                    clifford += 1
    charge_invariant = 0
    commutators = 0
    dual_transposes = 0
    for a, b in combinations(range(11), 2):
        spin = product(gamma[a], gamma[b])
        cs = product(charge, spin)
        for i in range(32):
            for j in range(32):
                lhs = sum(entry(spin, k, i) * entry(charge, k, j) for k in range(32))
                assert lhs + entry(cs, i, j) == 0
                charge_invariant += 1
        for c in range(11):
            sg, gs = product(spin, gamma[c]), product(gamma[c], spin)
            primal = canary.vector_action(a, b, c, False)
            dual = canary.vector_action(a, b, c, True)
            for row in range(32):
                for col in range(32):
                    rhs = sum(z * entry(gamma[d], row, col) for d, z in primal)
                    assert entry(sg, row, col) - entry(gs, row, col) == rhs
                    commutators += 1
            for d in range(11):
                primal_dc = sum(z for x, z in canary.vector_action(a, b, d, False) if x == c)
                dual_cd = sum(z for x, z in dual if x == d)
                assert dual_cd == -primal_dc
                dual_transposes += 1
    exterior = [chars.exterior(k) for k in range(6)]
    source_by_degree = [chars.invariant_dimension(chars.convolve(chars.convolve(exterior[3], exterior[1]), exterior[k])) for k in range(6)]
    return_by_degree = [chars.invariant_dimension(chars.convolve(chars.convolve(chars.convolve(exterior[3], exterior[1]), exterior[1]), exterior[k])) for k in range(6)]
    assert source_by_degree == [0, 0, 1, 0, 1, 0]
    assert return_by_degree == [0, 1, 0, 3, 0, 1]
    x_rows = set()
    for v in range(11):
        for s in range(32):
            maps = [{(j, beta): z for j, beta, z in source_coefficients(charge, gamma, kind, v, s)} for kind in (0, 1)]
            for key in maps[0].keys() | maps[1].keys():
                x_rows.add((maps[0].get(key, 0), maps[1].get(key, 0)))
    assert any(a * d != b * c for a, b in x_rows for c, d in x_rows)
    assert all(not (a and b) for a, b in x_rows)
    boost = BASE / "variance_canary.json"
    receipt = json.loads(boost.read_text())
    assert receipt["passed"] and receipt["full_J01_X_domain_checks"] == 22528
    assert receipt["full_J01_Y_domain_checks"] == 348480
    assert receipt["coordinate_representation"] == {"auxiliary_threeform_dual": True, "momentum_dual_vector": False, "old_vector_spinor_dual_vector": False}
    source = BASE / "receipt.json"
    split = json.loads(source.read_text())
    assert split["source_hom_dimension"] == 2 and split["return_hom_dimension"] == 5
    assert split["return_clifford_order_exact_minor_rank"] == 5
    assert split["projected_20_coordinate_span_rank"] == 4
    assert split["projected_rank_with_frozen_class"] == 5
    result = {
        "schema": "p04-aux165-variance-hom-independent-audit-v1",
        "clifford_entry_checks": clifford,
        "charge_invariance_entry_checks": charge_invariant,
        "spin_vector_commutator_entry_checks": commutators,
        "dual_is_negative_transpose_checks": dual_transposes,
        "source_hom_by_bilinear_degree": source_by_degree,
        "return_hom_by_bilinear_degree": return_by_degree,
        "X0_X1_disjoint_support_and_rank2": True,
        "Y_six_orders_rank5": True,
        "full_J01_X_Y_checks": [22528, 348480],
        "frozen_class_outside_scoped_composition_span": True,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in [boost, source, ROOT / "scripts/offshell11/p04_aux165_variance_canary.py", ROOT / "scripts/offshell11/p04_aux165_composition_screen.py"]},
        "scope": "Single free dual three-form 165, X degree zero, Y degree one, frozen old laws. Character completeness and exact real rank establish the 2 by 5 family. No claim about other auxiliaries, higher degrees, or physical closure.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(OUT, sha(OUT))


if __name__ == "__main__":
    main()
