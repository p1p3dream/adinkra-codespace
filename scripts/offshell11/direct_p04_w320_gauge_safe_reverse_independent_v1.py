#!/usr/bin/env python3
"""Independent direct Clifford replay of the three-term W320 gauge-null source."""

import hashlib
import itertools
import json
from functools import lru_cache
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
from certify_charge_channel_basis import product
from p04_aux330_composition_screen import ETA, IDENTITY, gamma_data, word
from p04_aux_hook_projector import hook

BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
WITNESS = BASE / "w320_gauge_safe_reverse_witness_v1.json"
PREVIOUS = BASE / "w320_allaux_gauge_selected_exact_v1.json"
OUT = BASE / "w320_gauge_safe_reverse_independent_v1.json"
G, C = gamma_data()


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def pair(axes, spin):
    return product(C, word(G, axes))[spin]


@lru_cache(maxsize=None)
def y_action(kind, index, alpha):
    if kind == "form1":
        axes = (index,)
    elif kind == "form3":
        axes = (0,) + index
    else:
        vector, axes = index
    result = []
    for u in range(11):
        factors = [word(G, axes), G[0]]
        metric = ETA[u]
        for axis in axes:
            metric *= ETA[axis]
        if kind == "hook2":
            factors.append(G[vector])
            metric *= ETA[vector]
        factors.append(G[u])
        action = IDENTITY
        for factor in factors:
            action = product(action, factor)
        output, sign = action[alpha]
        result.append((32 * u + output, metric * sign))
    return tuple(result)


def source_terms(epsilon, beta):
    terms = []
    for axis in range(1, 11):
        got, sign = pair((0, axis), epsilon)
        if got == beta:
            terms.append(("form1", axis, sign, -54))
    for pair_axes in itertools.combinations(range(1, 11), 2):
        got, sign = pair(pair_axes, epsilon)
        if got == beta:
            terms.append(("form3", pair_axes, ETA[0] * sign, 40))
    for vector in range(11):
        for pair_axes in itertools.combinations(range(11), 2):
            sign = hook(2, vector, pair_axes, 0, epsilon).get(beta, 0)
            if sign:
                terms.append(("hook2", (vector, pair_axes), sign, -1))
    return terms


def main():
    assert not OUT.exists()
    witness = json.loads(WITNESS.read_text())
    previous = json.loads(PREVIOUS.read_text())
    assert witness["passed"] and previous["passed"]
    assert witness["nonzero_source_coefficients"] == [[7, "-54"], [25, "40"], [61, "-1"]]
    assert [previous["labels"][i] for i in (7, 25, 61)] == [
        ["form1", 1, 0], ["form3", 0, 0], ["hook2", 0, 0]]
    reverse = [int(value) for value in previous["reverse_row"]]
    response = -54 * reverse[7] + 40 * reverse[25] - reverse[61]
    assert response == 1296

    checked = 0
    nontrivial_terms = 0
    first_mutation = None
    for epsilon in range(32):
        for beta in range(32):
            terms = source_terms(epsilon, beta)
            nontrivial_terms += len(terms)
            for alpha in range(32):
                raw = [0] * 352
                for kind, index, source_sign, coefficient in terms:
                    for coordinate, target_sign in y_action(kind, index, alpha):
                        raw[coordinate] += coefficient * source_sign * target_sign
                if any(raw):
                    raise AssertionError((epsilon, beta, alpha,
                                          [(i, value) for i, value in enumerate(raw) if value][:8]))
                checked += 352
                if first_mutation is None:
                    for kind, index, source_sign, _ in terms:
                        if kind == "form1":
                            coordinate, target_sign = y_action(kind, index, alpha)[0]
                            first_mutation = [alpha, beta, epsilon, coordinate,
                                              source_sign * target_sign]
                            break
    assert checked == 32768 * 352 and first_mutation is not None
    result = {
        "schema": "direct-p04-w320-gauge-safe-reverse-independent-v1",
        "passed": True,
        "three_source_coefficients": [[7, "-54"], [25, "40"], [61, "-1"]],
        "all_raw_gauge_cells_zero": True,
        "raw_gauge_cells_checked": checked,
        "nontrivial_source_terms_evaluated": nontrivial_terms,
        "reverse_cross_response": str(response),
        "one_coefficient_mutation_witness": first_mutation,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (WITNESS, PREVIOUS, Path(__file__))},
        "scope": "Independent direct Clifford/hook contraction on every 32^3 fixed p=e0 old-gauge input tuple, checking all 352 raw vector-spinor cells of the explicit form1/form3/hook2 combination. The source is gauge-null there and has nonzero restricted reverse response. Full return, other momenta, other new fermions and supersymmetry closure are not certified.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), checked, response)


if __name__ == "__main__":
    main()
