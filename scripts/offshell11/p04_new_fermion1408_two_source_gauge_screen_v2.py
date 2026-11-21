#!/usr/bin/env python3
"""Two-channel hook429/form165 source gauge screen for W1408."""
from __future__ import annotations

import hashlib
import itertools
import json
from fractions import Fraction
from pathlib import Path

from certify_charge_channel_basis import product
from p04_aux330_composition_screen import ETA, word
from p04_aux429_projector import H
from p04_new_fermion1408_hook429_probe_v2 import ETA, G, C, hook_return, projector

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
OUT = BASE / "new_fermion1408_two_source_gauge_screen_v2.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert json.loads((BASE / "new_fermion1408_hook429_gauge_canary_v2.json").read_text())["passed"]
    pairs = list(itertools.combinations(range(11), 2))
    c_gamma = {(a, b): product(C, word(G, (a, b)))
               for a, b in itertools.combinations(range(1, 11), 2)}
    rows = []
    nonzero = 0
    for epsilon in range(32):
        for beta in range(32):
            hook_source = {(a, b): H(0, a, b, 0, epsilon).get(beta, 0)
                           for a, b in pairs}
            hook_source = {key: value for key, value in hook_source.items() if value}
            form_source = {(a, b): ETA[0] * sign
                           for (a, b), matrix in c_gamma.items()
                           for target, sign in [matrix[epsilon]] if target == beta}
            row = []
            for source in (hook_source, form_source):
                w = projector({(a, b, 0): ETA[a] * ETA[b] * value
                               for (a, b), value in source.items()})
                row.append(hook_return(w, 0, 0, 1, 2))
            if any(row):
                nonzero += 1
            rows.append((epsilon, beta, row))
    first = next(row for epsilon, beta, row in rows if (epsilon, beta) == (0, 14))
    second = next(row for epsilon, beta, row in rows if (epsilon, beta) == (16, 30))
    assert first == [Fraction(-5360, 9), Fraction(-160, 9)]
    assert second == [Fraction(1040, 9), Fraction(160, 9)]
    determinant = first[0] * second[1] - first[1] * second[0]
    assert determinant != 0
    assert nonzero == 32
    result = {
        "passed": True,
        "momentum": "e0 nonnull",
        "new_charge": 0,
        "return_charge": 0,
        "target_separator": "lambda=H429(0;12)-20 form165-X0(0,1,2)",
        "source_channels": ["hook429: P1408(p^i H_{i,ab}epsilon)",
                            "form165-X0: P1408(p^i A_{i,ab}epsilon)"],
        "gauge_source_cells": 1024,
        "nonzero_gauge_source_cells": nonzero,
        "independent_rows": [
            {"gauge_spinor": 0, "X_charge": 14, "values": [str(x) for x in first]},
            {"gauge_spinor": 16, "X_charge": 30, "values": [str(x) for x in second]},
        ],
        "exact_determinant": str(determinant),
        "rank": 2,
        "deduction": "No nonzero linear combination of only these two source channels annihilates the tested gauge-separator row. Other degree-one A-to-W1408 Hom channels could cancel it.",
        "scope": "Two-source, one-return, one-target-separator necessary gauge test. Not a complete 20D source-Hom no-go or an A-to-A quotient rank result.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                          for path in (BASE / "new_fermion1408_hook429_gauge_canary_v2.json",
                                       BASE / "new_fermion1408_hook429_quotient_probe_v2.json")},
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(nonzero, determinant)


if __name__ == "__main__":
    main()
