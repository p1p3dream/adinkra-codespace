#!/usr/bin/env python3
"""Second quotient-separator failure of the three-source W1408 candidate."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

from certify_charge_channel_basis import product
from p04_aux330_composition_screen import ETA, word
from p04_aux429_projector import H
from p04_new_fermion1408_hook429_probe_v2 import G, C, hook_return, projector
from p04_new_fermion1408_three_source_lambda import gauge_sources

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
SOURCE = BASE / "new_fermion1408_three_source_lambda.json"
OUT = BASE / "new_fermion1408_three_source_holdout.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def candidate_w(epsilon, beta):
    hook, form = gauge_sources(epsilon, beta)
    raw = defaultdict(Fraction)
    for (i, a, b), value in hook.items():
        if i == 0:
            raw[a, b, 0] += ETA[a] * ETA[b] * value
        target, sign = product(G[i], G[0])[0]
        raw[a, b, target] += Fraction(-9, 10) * ETA[a] * ETA[b] * ETA[i] * value * sign
    for (i, a, b), value in form.items():
        if i == 0:
            raw[a, b, 0] += 7 * ETA[a] * ETA[b] * value
    return projector({key: value for key, value in raw.items() if value})


def main():
    assert json.loads(SOURCE.read_text())["passed"]
    # H(0;ab)=20 F3_X0(0,a,b) on the entire joint K_A source image.
    checked = 0
    for a, b in itertools.combinations(range(1, 11), 2):
        charge_word = product(C, word(G, (a, b)))
        for epsilon in range(32):
            hook = H(0, a, b, 0, epsilon)
            target, sign = charge_word[epsilon]
            for beta in range(32):
                form_value = ETA[0] * sign if beta == target else 0
                assert hook.get(beta, 0) == 20 * form_value
                checked += 1
    assert checked == 45 * 1024
    nonzero = 0
    first = None
    lambda12_nonzero = 0
    for epsilon in range(32):
        for beta in range(32):
            w = candidate_w(epsilon, beta)
            lambda12_nonzero += bool(hook_return(w, 0, 0, 1, 2))
            for a, b in itertools.combinations(range(1, 11), 2):
                value = hook_return(w, 0, 0, a, b)
                if value:
                    nonzero += 1
                    if first is None:
                        first = (epsilon, beta, a, b, value)
    assert lambda12_nonzero == 0
    assert nonzero == 896
    assert first == (0, 16, 2, 3, Fraction(-120))
    result = {
        "passed": True,
        "momentum": "e0 nonnull",
        "candidate_coefficients": ["1", "-9/10", "7"],
        "new_charge": 0,
        "return_charge": 0,
        "first_separator": "lambda12=H429(0;12)-20 form165_X0(0,1,2)",
        "first_separator_nonzero_gauge_cells": lambda12_nonzero,
        "holdout_separator": "lambda23=H429(0;23)-20 form165_X0(0,2,3)",
        "all_spatial_joint_KA_annihilation_cells": checked,
        "all_45_spatial_separator_gauge_cells": 32 * 32 * 45,
        "all_45_spatial_separator_nonzero_cells": nonzero,
        "first_nonzero_holdout": {"gauge_spinor": first[0], "X_charge": first[1],
                                  "hook_axes": [first[2], first[3]],
                                  "lambda_value": str(first[4])},
        "deduction": "The three-source combination passes lambda12 but fails lambda23 on a genuine joint K_A generator. It does not define an A/K_A quotient map. Additional source channels or return mixing are necessary.",
        "scope": "One fixed new/return charge pair and 45 spatial quotient separators. Not a no-go for the complete 20D source or 6D return Hom space.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                          for path in (SOURCE, BASE / "new_fermion1408_v2_independent_audit.json")},
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(nonzero, first)


if __name__ == "__main__":
    main()
