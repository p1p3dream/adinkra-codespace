#!/usr/bin/env python3
"""Necessary hook-quotient gauge response of all seven gamma2 W1408 paths."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import numpy as np

from p04_aux429_projector import H
from p04_new_fermion1408_form11_mixed_source_descent import gauge_vector_x1, raw_vector
from p04_new_fermion1408_gamma2_aa_span import add_row, determinant, reduce_mod_gauge
from p04_new_fermion1408_hook3_form1_gauge_rank import source_maps
from p04_new_fermion1408_hook_aa_residual import gauge_basis
from p04_new_fermion1408_hook429_probe_v2 import projector
from p04_new_fermion1408_hook_fixed_rank import COORDS, return_full
from p04_new_fermion1408_three_source_lambda import gauge_sources

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
OUT = BASE / "new_fermion1408_gamma2_composite_gauge.json"


def main():
    gauge = np.zeros((len(COORDS), 1024), dtype=np.int64)
    for epsilon in range(32):
        for row, key in enumerate(COORDS):
            for beta, value in H(*key, 0, epsilon).items():
                gauge[row, epsilon * 32 + beta] = value
    quotient_basis = gauge_basis(gauge)
    response = {}
    witnesses = []
    inputs = 0
    for epsilon in range(32):
        for beta in range(32):
            hook, form = gauge_sources(epsilon, beta)
            h1, h2, h3, _ = source_maps(hook, {}, 0)
            f1, f2, f3, _ = source_maps(form, {}, 0)
            vector = gauge_vector_x1(epsilon, beta)
            v = projector(raw_vector(vector, 0, 0))
            maps = (h1, h2, h3, f1, f2, f3, v)
            reduced = [reduce_mod_gauge(return_full(w), quotient_basis) for w in maps]
            inputs += 1
            for target_row in sorted(set().union(*(set(x) for x in reduced))):
                row = tuple(x.get(target_row, 0) for x in reduced)
                if add_row(response, row):
                    witnesses.append({
                        "gauge_spinor": epsilon, "X_charge": beta,
                        "target_hook_coord": list(COORDS[target_row]),
                        "seven_channel_response": [str(x) for x in row],
                    })
    assert inputs == 1024 and len(response) == 2
    witness_minor = determinant([[Fraction(x["seven_channel_response"][j])
                                  for j in (0, 1)] for x in witnesses])
    assert witness_minor != 0
    extra = [Fraction(-8, 7), Fraction(36, 35), 0, 1, 0, 0, 0]
    assert all(sum(Fraction(row["seven_channel_response"][j]) * extra[j]
                   for j in range(7)) == 0 for row in witnesses)
    # Full scan above gives rank at most two. The two witness rows give rank
    # at least two, so the composite-gauge kernel has dimension five.
    result = {
        "passed": True,
        "fixed_new_return_charge": [0, 0],
        "momentum": "e0",
        "hook_target_gauge_rank": len(quotient_basis),
        "complete_joint_gauge_inputs_scanned": inputs,
        "two_quotient_response_witnesses": witnesses,
        "minor_H1_H2": str(witness_minor),
        "rank_lower_bound": 2,
        "rank_upper_bound": 2,
        "rank_upper_bound_reason": "All 1024 joint-gauge generators and every hook quotient coordinate were scanned exactly.",
        "exact_composite_gauge_response_rank": 2,
        "exact_composite_gauge_kernel_dimension": 5,
        "extra_non_strict_kernel_line_H1_H2_H3_F1_F2_F3_V": [str(x) for x in extra],
        "deduction": "The unique fixed-pair hook return admits one additional gamma2 source direction whose return is gauge-valued, even though the source itself is not zero. This is a necessary hook-target condition, not a full auxiliary gauge graph.",
        "input_sha256": {
            str(path.relative_to(ROOT)): hashlib.sha256(path.read_bytes()).hexdigest()
            for path in (BASE / "new_fermion1408_gamma2_completeness.json",
                         BASE / "new_fermion1408_gamma2_aa_span.json")},
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(inputs, witness_minor)


if __name__ == "__main__":
    main()
