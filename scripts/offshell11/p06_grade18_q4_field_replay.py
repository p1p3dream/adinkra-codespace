#!/usr/bin/env python3
"""Independent H3 tensor Lambda3 q4 hook Clebsch and invariant-pair replay."""
from __future__ import annotations

import hashlib
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
SOURCE = BASE / "actual-image-curvature-fourform-grade18-q4-theta26-20010-longitudinal.json"
KOSZUL = BASE / "actual-image-curvature-fourform-koszul-finite-presentation.json"
VALUES = (1, 2, 3, 4, 5, 0, -5, -4, -3, -2, -1)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def act(state: dict[tuple[tuple[int, ...], tuple[int, ...]], int], root: int, up: bool):
    out = defaultdict(int)
    def move(index: int):
        value = VALUES[index]
        k = root + 1
        if root < 4:
            if up and value == k + 1:
                return VALUES.index(k), 1
            if up and value == -k:
                return VALUES.index(-(k + 1)), -1
            if not up and value == k:
                return VALUES.index(k + 1), 1
            if not up and value == -(k + 1):
                return VALUES.index(-k), -1
        else:
            if up and value == 0:
                return VALUES.index(5), 2
            if up and value == -5:
                return VALUES.index(0), -1
            if not up and value == 5:
                return VALUES.index(0), 1
            if not up and value == 0:
                return VALUES.index(-5), -2
        return None
    for (symmetric, form), coefficient in state.items():
        for slot, index in enumerate(symmetric):
            changed = move(index)
            if changed:
                new = list(symmetric)
                new[slot] = changed[0]
                out[(tuple(sorted(new)), form)] += coefficient * changed[1]
        for slot, index in enumerate(form):
            changed = move(index)
            if changed:
                new = list(form)
                new[slot] = changed[0]
                if len(set(new)) != len(new):
                    continue
                inversions = sum(new[i] > new[j] for i in range(len(new)) for j in range(i + 1, len(new)))
                out[(symmetric, tuple(sorted(new)))] += coefficient * changed[1] * (-1 if inversions & 1 else 1)
    return {key: value for key, value in out.items() if value}


def combine(states, coefficients):
    out = defaultdict(int)
    for state, factor in zip(states, coefficients):
        for key, value in state.items():
            out[key] += factor * value
    return {key: value for key, value in out.items() if value}


def d5_short_raise(state):
    e4 = lambda x: act(x, 3, True)
    e5 = lambda x: act(x, 4, True)
    return combine((e5(e5(e4(state))), e5(e4(e5(state))), e4(e5(e5(state)))), (1, -2, 1))


def main() -> None:
    source = json.loads(SOURCE.read_text())
    koszul = json.loads(KOSZUL.read_text())
    assert source["passed"] and source["regular_q4_typing_valid"] and koszul["passed"]
    highest = {
        ((0, 0, 0), (1, 2, 3)): 1,
        ((0, 0, 1), (0, 2, 3)): -1,
        ((0, 0, 2), (0, 1, 3)): 1,
        ((0, 0, 3), (0, 1, 2)): -1,
    }
    assert all(not act(highest, root, True) for root in range(5))
    paths = source["final_paths"]
    coeffs = source["integer_path_coefficients"]
    assert len(paths) == len(coeffs) == 29
    columns = []
    for path in paths:
        state = highest
        for root in path:
            state = act(state, root, False)
        columns.append(state)
    descendant = combine(columns, coeffs)
    assert descendant and all(not act(descendant, root, True) for root in range(4))
    assert not d5_short_raise(descendant)
    physical = ((5, 5, 5), (0, 1, 2))
    coefficient = descendant.get(physical, 0)
    assert coefficient == -168
    # The longest Weyl involution maps the matching opposite form to
    # w3 wedge w2 wedge w1. Its charge sign and reversal yield -168;
    # g(v_i,w_i)=1/2 gives antidiagonal determinant -1/8.
    opposite = ((5, 5, 5), (8, 9, 10))
    matching = descendant.get(physical, 0)
    charge = -1  # Three zero-weight z labels contribute -1.
    reversed_form = tuple(10 - i for i in physical[1])
    inversions = sum(reversed_form[i] > reversed_form[j]
                     for i in range(3) for j in range(i + 1, 3))
    weyl_sign = charge * (-1 if inversions & 1 else 1)
    assert tuple(sorted(reversed_form)) == opposite[1]
    pairing = Fraction(-matching * weyl_sign, 8)
    assert pairing == 21
    assert source["abstract_physical_coordinate"] == coefficient
    assert Fraction(source["abstract_opposite_invariant_pairing"]) == pairing
    receipt = {
        "schema": "p06-grade18-q4-field-replay-v1", "passed": True,
        "regular_source_domain": source["regular_source_domain"],
        "highest_terms": 4, "highest_raising_checks": 5,
        "paths_replayed": len(paths), "descendant_support": len(descendant),
        "D5_raising_checks": 5, "physical_coordinate": coefficient,
        "opposite_weyl_sign": weyl_sign, "metric_determinant": "-1/8",
        "invariant_pairing": str(pairing), "source_receipt_sha256": sha(SOURCE),
        "scope": "Independent four-term E3 H3 tensor Lambda3 highest, 29-path D5 lowering, and nonzero physical pairing. Overall source Hom scale remains free; C_sigma and selector separate.",
    }
    out = BASE / "actual-image-curvature-fourform-grade18-q4-field-replay.json"
    out.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(out))


if __name__ == "__main__":
    main()
