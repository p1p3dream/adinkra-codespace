#!/usr/bin/env python3
"""Independent N10 Clifford-CAR and exterior normalization controls."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import defaultdict
from pathlib import Path

from p06_grade12_h11_n10_weight_row_independent_audit import wick
from p06_selector_n8_radial_wedge_control import wedge as symmetric_wedge
import vector_grade14_transverse_scalar_coordinate_charge_dual as split

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
PRIMARY = BASE / "actual-image-selector-n10-radial-wedge-chevalley-control.json"
OUT = BASE / "actual-image-selector-n10-radial-wedge-independent-audit.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert json.loads(PRIMARY.read_text())["passed"]
    anticommutators = 0
    nonzero_pairings = 0
    for i, j in itertools.combinations(range(16), 2):
        metric = split.radial_b(i, j)
        nonzero_pairings += bool(metric)
        for state in range(256):
            output = defaultdict(int)
            for first, second in ((i, j), (j, i)):
                coefficient, middle = split.prime_act(second, state)
                if not coefficient:
                    continue
                step, target = split.prime_act(first, middle)
                if step:
                    output[target] += coefficient * step
            assert {key: value for key, value in output.items() if value} == (
                {state: 2 * metric} if metric else {})
            anticommutators += 1
    assert nonzero_pairings == 8

    all_words = list(itertools.combinations(range(16), 10))
    chosen = [all_words[(k * 1031 + 19) % len(all_words)] for k in range(64)]
    chosen += [(0, 1, 2, 3, 4, 5, 6, 8, 14, 15)]
    chosen = list(dict.fromkeys(chosen))
    states = (0, 1, 15, 31, 63, 127, 128, 255)
    nonzero = 0
    for word in chosen:
        for state in states:
            independent = wick(word, state)
            assert independent == symmetric_wedge(word, state), (word, state)
            nonzero += bool(independent)
    assert nonzero
    report = {
        "schema": "p06-grade12-h11-n10-wedge-independent-audit-v1",
        "passed": True,
        "all_clifford_anticommutators_checked": anticommutators,
        "nonzero_metric_pairs": nonzero_pairings,
        "chevalley_vs_symmetric_decatuple_state_checks": len(chosen) * len(states),
        "nonzero_wedge_controls": nonzero,
        "input_sha256": {str(PRIMARY.relative_to(ROOT)): sha(PRIMARY)},
        "scope": "Independent CAR verification on all 120 generator pairs and 256 radial states, plus deterministic 10-word Chevalley versus 1/n exterior recurrence controls. This binds normalization canaries, not the full N10 selected row.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
