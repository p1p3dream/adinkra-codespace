#!/usr/bin/env python3
"""Two independent old A-to-hook cross rows and their W320 duplicate cancellation."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import numpy as np

import p04_aux_mixed_y_gauge_gate as gate
from p04_aux429_projector import H
from p04_new_fermion1408_gamma2_aa_span import reduce_mod_gauge
from p04_new_fermion1408_hook_aa_residual import gauge_basis
from p04_new_fermion1408_hook_fixed_rank import COORDS

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
FROZEN = BASE / "all11_gauge_solution.json"
DUPLICATE = BASE / "new_fermion320_hook_duplicate_identity.json"
OUT = BASE / "new_fermion320_hook_cross_duplicate.json"
INDEX = {key: i for i, key in enumerate(COORDS)}


def main():
    frozen = json.loads(FROZEN.read_text())
    assert json.loads(DUPLICATE.read_text())["passed"]
    gauge = np.zeros((605, 1024), dtype=np.int64)
    x = np.zeros((605, 352), dtype=np.int64)
    for eps in range(32):
        for row, key in enumerate(COORDS):
            for beta, value in H(*key, 0, eps).items():
                gauge[row, eps * 32 + beta] = value
    for field in range(352):
        v, spin = divmod(field, 32)
        for row, key in enumerate(COORDS):
            x[row, field] = H(*key, v, spin).get(0, 0)
    quotient = gauge_basis(gauge)
    cases = [("form1", (1,), (1, 0, 1), Fraction(-729)),
             ("form2", (1, 2), (1, 2, 10), Fraction(45))]
    witnesses = []
    for name, axes, target, expected in cases:
        coeff = [Fraction(v) for v in next(item for item in frozen["per_irrep"]
                                          if item["irrep"] == name)["coefficient_matrix"][0]]
        j = gate.INDEX[name].index(axes)
        source = [Fraction(0)] * 352
        for q, value in enumerate(coeff):
            if value:
                for u in range(11):
                    spin, sign = gate.y_word(name, j, gate.FORM_ORDERS[q], u)[0]
                    source[32 * u + spin] += value * sign
        old = {key: sum(Fraction(int(x[row, field])) * source[field]
                        for field in range(352))
               for row, key in enumerate(COORDS)}
        old = {key: value for key, value in old.items() if value}
        reduced = reduce_mod_gauge(old, quotient)
        assert reduced[INDEX[target]] == expected
        # The duplicate W320 source is -P320 Y_old on this source copy;
        # X_hook P320=X_hook, so its full target is exactly -old.
        new = {key: -value for key, value in old.items()}
        assert not reduce_mod_gauge({key: old.get(key, 0) + new.get(key, 0)
                                     for key in set(old) | set(new)}, quotient)
        witnesses.append({
            "source_copy": name + "-X0", "source_axes": list(axes),
            "hook_target": list(target),
            "old_quotient_coefficient": str(reduced[INDEX[target]]),
            "old_quotient_support": len(reduced),
            "W320_duplicate_coefficient": str(-expected),
            "complete_target_cancellation_by_minus_P320_Y_old": True,
        })
    result = {
        "passed": True,
        "momentum": "e0", "charge_pair": [0, 0],
        "auxiliary": "original frozen ten-copy A",
        "two_distinct_source_irrep_cross_witnesses": witnesses,
        "operator_identity": "X_hook P320=X_hook, so -P320 Y_old cancels X_hook Y_old on any source copy",
        "gauge_reason": "The sealed old gauge cycle has Y_old K_A subset Kpsi and X_hook Kpsi subset K_A; therefore this duplicate cancellation preserves the composite hook quotient gauge condition at all charges.",
        "scope": "Two distinct offdiagonal A-to-hook quotient witnesses and exact duplicate cancellation in the old-F operator span. No full block basis change, W gauge graph, or off-shell closure is established.",
        "input_sha256": {str(path.relative_to(ROOT)): hashlib.sha256(path.read_bytes()).hexdigest()
                         for path in (FROZEN, DUPLICATE)},
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(witnesses)


if __name__ == "__main__":
    main()
