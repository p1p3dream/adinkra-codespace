#!/usr/bin/env python3
"""Bounded fixed-pair hook repair through W320 plus the W1408 M channel."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import numpy as np

import p04_aux_mixed_y_gauge_gate as gate
from p04_aux429_projector import H
from p04_new_fermion1408_gamma2_aa_span import COORDS, reduce_mod_gauge
from p04_new_fermion1408_hook3_form1_gauge_rank import source_maps
from p04_new_fermion1408_hook_aa_residual import gauge_basis
from p04_new_fermion1408_hook_fixed_rank import projected_hook_basis, return_full

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
SOURCE = BASE / "new_fermion320_gamma2_composite_gauge.json"
FROZEN = BASE / "all11_gauge_solution.json"
OUT = BASE / "new_fermion320_gamma2_hook_repair.json"
INDEX = {key: i for i, key in enumerate(COORDS)}


def old_hook_target(hook, old_x, coeff):
    source = np.zeros(352, dtype=np.int64)
    denominator = 155520  # Common multiple of all frozen and repair terms.
    assert all((x * denominator).denominator == 1 for x in coeff)
    for key, value in hook.items():
        j = INDEX[key]
        for q, order in enumerate(gate.HOOK_ORDERS):
            scale = int(coeff[q] * denominator)
            if not scale:
                continue
            for u in range(11):
                spin, sign = gate.y_word("hook2", j, order, u)[0]
                source[32 * u + spin] += scale * value * sign
    target = old_x @ source
    return {key: Fraction(int(target[row]), denominator)
            for row, key in enumerate(COORDS) if target[row]}


def main():
    frozen = json.loads(FROZEN.read_text())
    old = [Fraction(x) for x in next(x for x in frozen["per_irrep"]
                                   if x["irrep"] == "hook2")["coefficient_matrix"][0]]
    assert old == [Fraction(27, 80), Fraction(51, 160), Fraction(3, 160), Fraction(-3, 16)]
    desired = [Fraction(-17, 9720), Fraction(-1, 540), Fraction(0), Fraction(0)]
    delta = [desired[i] - old[i] for i in range(4)]
    w320 = delta + [Fraction(2923, 486)] + [Fraction(0)] * 5 + [Fraction(-27, 20)] + [Fraction(0)] * 5
    assert len(w320) == 16
    response = json.loads(SOURCE.read_text())
    assert response["exact_composite_gauge_response_rank"] == 2
    assert all(sum(Fraction(x) * coefficient for x, coefficient in
                   zip(witness["channel_values"], w320)) == 0
               for witness in response["independent_response_witnesses"])
    mutated = w320.copy()
    mutated[4] += 1
    assert any(sum(Fraction(x) * coefficient for x, coefficient in
                   zip(witness["channel_values"], mutated))
               for witness in response["independent_response_witnesses"])
    gauge = np.zeros((605, 1024), dtype=np.int64)
    old_x = np.zeros((605, 352), dtype=np.int64)
    for eps in range(32):
        for row, key in enumerate(COORDS):
            for beta, value in H(*key, 0, eps).items():
                gauge[row, eps * 32 + beta] = value
    for field in range(352):
        v, spin = divmod(field, 32)
        for row, key in enumerate(COORDS):
            old_x[row, field] = H(*key, v, spin).get(0, 0)
    quotient = gauge_basis(gauge)
    nonzero_prequotient = 0
    for triple in COORDS:
        hook = projected_hook_basis(*triple)
        old_target = old_hook_target(hook, old_x, old)
        w320_target = old_hook_target(hook, old_x, delta)
        h1, h2, _, _ = source_maps(hook, {})
        # M has hook coefficients (-1/9,1/10,0), with overall 1/3.
        w = {key: (Fraction(-1, 27) * h1.get(key, 0) +
                   Fraction(1, 30) * h2.get(key, 0))
             for key in set(h1) | set(h2)}
        w1408_target = return_full({key: value for key, value in w.items() if value})
        combined = {key: old_target.get(key, 0) + w320_target.get(key, 0)
                    + w1408_target.get(key, 0) - hook.get(key, 0)
                    for key in set(old_target) | set(w320_target) |
                               set(w1408_target) | set(hook)}
        nonzero_prequotient += sum(bool(x) for x in combined.values())
        assert not reduce_mod_gauge(combined, quotient), triple
    result = {
        "passed": True,
        "momentum": "e0", "charge_pair": [0, 0],
        "auxiliary": "original frozen ten-copy A",
        "additional_fermions": ["one W320", "one W1408"],
        "frozen_old_hook_return_coefficients": [str(x) for x in old],
        "W320_raw_16_source_coefficients": [str(x) for x in w320],
        "W320_effective_hook_coefficients": [str(x) for x in delta],
        "W1408_M_coefficient": "1/3",
        "translation_coefficient": "1",
        "W320_hook_composite_gauge_response_exact_zero": True,
        "W320_gauge_coefficient_mutation_detected": True,
        "projected_pure_hook_source_columns_checked": len(COORDS),
        "nonzero_prequotient_combined_target_entries": nonzero_prequotient,
        "all_pure_hook_AA_residuals_zero_mod_KA_hook": True,
        "scope": "Exact fixed pair00 pure-hook block repair and necessary hook-return gauge compatibility on the frozen ten-copy A. It does not establish W320 source/gauge graph, other auxiliary A-A blocks, other charges, cross blocks, or off-shell closure. W320 is isomorphic to the old gravitino quotient representation and may be a duplicate/basis change.",
        "input_sha256": {str(path.relative_to(ROOT)): hashlib.sha256(path.read_bytes()).hexdigest()
                         for path in (SOURCE, FROZEN)},
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(len(COORDS), nonzero_prequotient)


if __name__ == "__main__":
    main()
